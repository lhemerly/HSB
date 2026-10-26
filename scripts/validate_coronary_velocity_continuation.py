#!/usr/bin/env python3
"""Velocity continuation audit, exact optimizer roundtrips and resume replay."""
import argparse
import copy
from pathlib import Path
import time

import numpy as np
import torch

import coronary_response_operator as response
import coronary_spatial_response as spatial
import coronary_velocity_response as velocity
import diagnose_coronary_representation as io
import continue_coronary_velocity as training
import coronary_lbfgs_checkpoint as checkpoints
import tempfile
import shutil
import train_coronary_boundary as pipeline
import train_coronary_response as base
import validate_coronary_response as operator
import validate_coronary_spatial as independent
from prepare_coronary_reference import sha
from validate_coronary_representation import compare_metrics


def reference_kernels(record, context):
    c=context['spatial'];n=c['n'];ports=c['outlets']
    a=c['flow_base']+operator.mlp(record['flow_decoder'],c['flow_input']).reshape(n,6,4)
    b=c['pressure_base']+operator.mlp(record['pressure_decoder'],c['pressure_input']).reshape(n,ports,3,4)
    a=a.clone();b=b.clone();a[...,3:]=context['fixed_flow_pressure'];b[...,3:]=context['fixed_outlet_pressure']
    return a,b


def reference_objective(predictions,cases,norm):
    relative=[];ordinary=[]
    for c in cases:
        p=predictions[c['case']][:,:,:3];truth=c['truth'][c['frames'],:,:3]
        error=(p-truth)/norm['velocity_scale']
        for w in [c['weights']]+[r['weights'] for r in c['regions']]:
            numerator=np.sum(np.sum(error*error,axis=2)*w)
            denominator=np.sum(np.sum((truth/norm['velocity_scale'])**2,axis=2)*w)
            relative.append(numerator/denominator)
        ordinary.append(np.sum(error**2*c['loss_weight'].numpy()[None,:,:3])/(4*len(error)))
    return float(np.mean(np.maximum(np.array(relative)/training.LIMIT**2-1,0)**2)+training.TIE_WEIGHT*np.mean(ordinary))


def analytic():
    torch.manual_seed(423);rng=np.random.default_rng(423);checks=0;derivatives=0;errors=[]
    case,norm=operator.fixture();graph=response.prepare_graph(case,norm)
    for mode in spatial.MODES:
        reference=spatial.SpatialResponse(response.ResponseModel(8,2).export(),mode,16).eval()
        model=velocity.VelocityResponse(reference.export());context=model.context(graph);conditions=response.conditions(case,norm)
        with torch.no_grad():
            initial=model(context,*conditions)
            np.testing.assert_array_equal(initial,reference(context['spatial'],*conditions));checks+=1
            a,b=reference_kernels(model.export(),context)
            for x,y in zip(model.kernels(context),(a,b),strict=True):np.testing.assert_array_equal(x,y);checks+=1
            np.testing.assert_allclose(initial,operator.explicit_contraction(a.numpy(),b.numpy(),*(x.numpy() for x in conditions)),rtol=3e-5,atol=2e-5);checks+=1
            assert torch.count_nonzero(model(context,conditions[0]*0,conditions[1]*0))==0;checks+=1
        record=model.export();restored=velocity.load_model(record)
        with torch.no_grad():np.testing.assert_array_equal(restored(restored.context(graph),*conditions),initial);checks+=1
        # Arbitrary hidden-feature changes must not alter pressure.
        with torch.no_grad():
            model.flow_decoder.layers[0].weight.add_(.1);model.pressure_decoder.layers[0].weight.add_(.2)
            changed=model(context,*conditions);np.testing.assert_array_equal(changed[:,:,3],initial[:,:,3]);checks+=1
            assert not torch.equal(changed[:,:,:3],initial[:,:,:3]);checks+=1
        model=velocity.load_model(record).double()
        context={**context,'spatial':{k:v.double() if isinstance(v,torch.Tensor) else v for k,v in context['spatial'].items()},
                 'fixed_flow_pressure':context['fixed_flow_pressure'].double(),'fixed_outlet_pressure':context['fixed_outlet_pressure'].double()}
        condition=[x.double() for x in conditions];cases=[];contexts={}
        for name,frames,scale in [('short',2,.7),('long',5,1.3)]:
            cond=[x[:frames]*scale for x in condition]
            with torch.no_grad():pred=model(context,*cond).numpy()
            truth=pred.copy();truth[:,:,:3]=.6*pred[:,:,:3]+.04*np.cos(np.arange(pred[:,:,:3].size).reshape(pred[:,:,:3].shape))
            truth*=np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
            w=rng.uniform(.1,1,5);w/=w.sum();wr=rng.uniform(.1,1,5);wr[0]=0;wr/=wr.sum()
            cases.append({'case':name,'split':'train','truth':truth,'frames':list(range(frames)),
                          'weights':w,'regions':[{'name':'roi','weights':wr}],'response_conditions':cond,
                          'loss_weight':torch.from_numpy(rng.uniform(.1,1,(5,4)))})
            contexts[name]=context
        training.attach(cases,norm)
        def loss():
            with torch.no_grad():pred={c['case']:model(context,*c['response_conditions']).numpy()*np.array([norm['velocity_scale']]*3+[norm['pressure_scale']]) for c in cases}
            return reference_objective(pred,cases,norm)
        initial_loss=loss();model.zero_grad(set_to_none=True);actual=training.objective_backward(model,contexts,cases)
        np.testing.assert_allclose(actual,initial_loss,rtol=1e-12,atol=1e-12);checks+=1
        for parameter in [model.flow_decoder.layers[0].weight,model.flow_decoder.layers[-1].weight,model.pressure_decoder.layers[-1].bias]:
            for index in np.linspace(0,parameter.numel()-1,4,dtype=int):
                gradient=float(parameter.grad.reshape(-1)[index]);before=float(parameter.detach().reshape(-1)[index]);epsilon=1e-6
                with torch.no_grad():parameter.reshape(-1)[index]=before+epsilon
                plus=loss()
                with torch.no_grad():parameter.reshape(-1)[index]=before-epsilon
                minus=loss()
                with torch.no_grad():parameter.reshape(-1)[index]=before
                numerical=(plus-minus)/(2*epsilon);np.testing.assert_allclose(gradient,numerical,rtol=3e-5,atol=1e-7)
                errors.append(abs(gradient-numerical));derivatives+=1
        for decoder in [model.flow_decoder,model.pressure_decoder]:
            for p in [decoder.layers[-1].weight,decoder.layers[-1].bias]:assert torch.count_nonzero(p.grad[3::4])==0;checks+=1
        frozen=model.reference.export();parameters=[p for p in model.parameters() if p.requires_grad]
        optimizer=torch.optim.LBFGS(parameters,**training.SETTINGS)
        def closure():optimizer.zero_grad(set_to_none=True);return training.objective_backward(model,contexts,cases)
        optimizer.step(closure);assert loss()<initial_loss;velocity.assert_frozen(model,frozen);checks+=2
        for split in ['validation','evaluation_reserved']:
            bad=copy.deepcopy(cases);bad[0]['split']=split
            try:training.attach(bad,norm)
            except AssertionError:checks+=1
            else:raise AssertionError('held-out constraint weights accepted')
        for corrupt in [{'schema':'bad'},{'reference_fingerprint':'bad'},{'fixed_flow_pressure':torch.zeros(1)}]:
            try:model.kernels(context|corrupt)
            except AssertionError:checks+=1
            else:raise AssertionError('malformed context accepted')
        malformed=copy.deepcopy(record);malformed['schema']='bad'
        try:velocity.load_model(malformed)
        except AssertionError:checks+=1
        else:raise AssertionError('malformed model accepted')
    return {'checks':checks,'finite_difference_parameter_scalars':derivatives,'maximum_gradient_error':max(errors)}



def checkpoint_checks():
    count=0
    class Model(torch.nn.Module):
        def __init__(self,dtype):
            super().__init__();self.z=torch.nn.Parameter(torch.tensor([2.1,-1.3,.4],dtype=dtype))
        def export(self):return {'z':self.z.detach().tolist()}
    def step(model,optimizer):
        def closure():
            optimizer.zero_grad(set_to_none=True)
            z=model.z;loss=(z[0]+2*z[1]-.3)**2+3*(z[1]-.4*z[2]+.8)**2+.2*(z[2]-.2)**4
            loss.backward();return float(loss.detach())
        optimizer.step(closure)
    for dtype in [torch.float32,torch.float64]:
        with tempfile.TemporaryDirectory() as temp:
            root=Path(temp);model=Model(dtype);optimizer=torch.optim.LBFGS(model.parameters(),**training.SETTINGS)
            for _ in range(2):step(model,optimizer)
            path=root/'model.json';io.save(path,model.export());binding={'fixture':'authored-quartic','version':1}
            checkpoints.save(root/'state',path,model,optimizer,binding)
            restored=Model(dtype)
            with torch.no_grad():restored.z.copy_(model.z)
            other=torch.optim.LBFGS(restored.parameters(),**training.SETTINGS)
            checkpoints.load(root/'state',path,restored,other,binding)
            checkpoints.equal(optimizer.state_dict(),other.state_dict());count+=1
            for _ in range(3):step(model,optimizer);step(restored,other)
            assert torch.equal(model.z,restored.z);checkpoints.equal(optimizer.state_dict(),other.state_dict());count+=2
            loaded=Model(dtype)
            with torch.no_grad():loaded.z.copy_(torch.tensor(io.read(path)['z'],dtype=dtype))
            correct=lambda:torch.optim.LBFGS(loaded.parameters(),**training.SETTINGS)
            wrong=torch.optim.LBFGS(loaded.parameters(),**(training.SETTINGS|{'lr':.5}))
            for fn in [lambda:checkpoints.load(root/'state',path,loaded,correct(),{'fixture':'wrong'}),
                       lambda:checkpoints.load(root/'state',path,model,optimizer,binding),
                       lambda:checkpoints.load(root/'state',path,loaded,wrong,binding)]:
                try:fn()
                except AssertionError:count+=1
                else:raise AssertionError('mismatched optimizer checkpoint admitted')
            shutil.copytree(root/'state',root/'corrupt')
            with (root/'corrupt/tensors.npz').open('ab') as stream:stream.write(b'corrupt')
            try:checkpoints.load(root/'corrupt',path,loaded,correct(),binding)
            except AssertionError:count+=1
            else:raise AssertionError('corrupt tensor checkpoint admitted')
    return {'checks':count,'dtypes':['float32','float64'],'uninterrupted_and_restored_states_exact':True}


def audit(root):
    contract=io.read(root/'contract.json');selected=io.read(root/'selection.json');done=io.read(root/'completion.json')
    assert contract['optimizer_settings']==training.SETTINGS and contract['training_velocity_limit']==training.LIMIT and contract['ordinary_tie_weight']==training.TIE_WEIGHT
    for name in ['contract','normalization','model']:assert sha(root/(name+'.json'))==selected[name+'_sha256']
    for p,h in contract['sources_sha256'].items():assert sha(p)==h==sha(root/'sources'/Path(p).name)
    bound,config,manifest,source,cases,norm,initial,contexts=training.prepare()
    assert bound==contract['initial_sha256'] and norm==io.read(root/'normalization.json') and initial.export()==io.read(root/'initial-model.json')
    reference=initial.reference.export();graphs={c['case']:c['response_graph'] for c in cases};stages={};metadata=io.read(root/'contexts.json')
    for c,item in zip(cases,metadata,strict=True):
        key=c['case'];assert item['case']==key;path=root/'contexts'/(key+'.npz');assert sha(path)==item['sha256']
        independent_context,stages[key]=independent.reference_context(reference,graphs[key]);context=contexts[key]
        with np.load(path) as saved:
            for k,v in context['spatial'].items():
                if isinstance(v,torch.Tensor):np.testing.assert_array_equal(saved[k],v)
            for k,v in independent_context.items():np.testing.assert_allclose(v,context['spatial'][k],rtol=2e-7,atol=2e-7)
            a,b=independent.reference_kernels(reference,context['spatial'])
            for k,v in [('fixed_flow_pressure',a[...,3:]),('fixed_outlet_pressure',b[...,3:])]:
                np.testing.assert_array_equal(saved[k],v);np.testing.assert_array_equal(context[k],v)
        c['response_graph']=context
    history=io.read(root/'progress.json');steps=[0]+[s for s in range(1,contract['steps']+1) if s%contract['report_every']==0 or s==contract['steps']]
    assert [r['step'] for r in history]==steps and selected['selected_step']==done['selected_step']==contract['steps']
    baseline=np.load(root/'prediction-0000.npz');maximum=0.;count=0;previous_calls=0;final_numerical=[]
    for row in history:
        step=row['step'];path=root/f'model-{step:04}.json';assert sha(path)==row['model_sha256']
        record=io.read(path);model=velocity.load_model(record);velocity.assert_frozen(model,reference)
        if step==0:assert record==initial.export()
        else:assert row['closure_calls']>previous_calls and row['optimizer_iterations']==step;previous_calls=row['closure_calls']
        assert sha(root/f'prediction-{step:04}.npz')==row['predictions_sha256'];losses=[];all_metrics=[]
        with np.load(root/f'prediction-{step:04}.npz') as saved:
            for c,reported in zip(cases,row['cases'],strict=True):
                key=c['case'];prediction=saved[key];assert reported['case']==key
                np.testing.assert_array_equal(prediction,response.predict(model,c,norm));np.testing.assert_array_equal(prediction[:,:,3],baseline[key][:,:,3])
                truth=c['truth'][c['frames']];args=(prediction,truth,c['p_base'][c['frames']],c['p_ref'][c['frames']])
                compare_metrics(*args,c['weights'],norm,reported['metrics']['global'])
                for region in c['regions']:compare_metrics(*args,region['weights'],norm,reported['metrics']['regions'][region['name']])
                values=[reported['metrics']['global'],*reported['metrics']['regions'].values()];all_metrics.extend(values)
                assert reported['training_gate_passed']==all(m['velocity_relative_l2']<.2 and m['pressure_difference_relative_l2']<.3 for m in values)
                error=(prediction-truth)/([norm['velocity_scale']]*3+[norm['pressure_scale']])
                losses.append(float(np.mean(np.sum(error**2*c['loss_weight'].numpy()[None],axis=(1,2)))/4))
                np.testing.assert_allclose(reported['loss'],losses[-1],rtol=1e-13,atol=1e-13)
                a,b=reference_kernels(record,contexts[key]);actual_kernels=model.kernels(contexts[key])
                np.testing.assert_array_equal(a,actual_kernels[0].detach());np.testing.assert_array_equal(b,actual_kernels[1].detach())
                raw=operator.explicit_contraction(a.numpy(),b.numpy(),*(x.numpy() for x in c['response_conditions']))
                normalized=prediction.copy();normalized[:,:,3]-=c['p_base'][c['frames']];normalized/=[norm['velocity_scale']]*3+[norm['pressure_scale']]
                discrepancy=float(np.abs(raw-normalized).max());maximum=max(maximum,discrepancy)
                passed=bool(np.allclose(raw,normalized,rtol=3e-5,atol=2e-5))
                if step==steps[-1]:final_numerical.append(passed)
                count+=1
            np.testing.assert_allclose(row['constraint_objective'],reference_objective(saved,cases,norm),rtol=2e-12,atol=1e-13)
        np.testing.assert_allclose(row['training_score'],np.mean(losses),rtol=1e-13)
        v=max(m['velocity_relative_l2'] for m in all_metrics);p=max(m['pressure_difference_relative_l2'] for m in all_metrics)
        assert row['absolute_gate']=={'maximum_velocity_relative_l2':v,'maximum_pressure_difference_relative_l2':p,'maximum_threshold_ratio':max(v/.2,p/.3),'passed':v<.2 and p<.3}
        assert row['training_gate_passed']==row['absolute_gate']['passed'] and row['pressure_unchanged']
    assert selected['numerical_gate_passed']==all(final_numerical) and selected['report']==history[-1]
    assert done['closure_calls']==previous_calls and sha(root/'model.json')==sha(root/f"model-{contract['steps']:04}.json")
    final=velocity.load_model(io.read(root/'model.json'));changed={}
    for name,p in final.state_dict().items():
        changed[name]=int(torch.count_nonzero(p!=initial.state_dict()[name]))
        if name.startswith('reference.'):assert changed[name]==0
    validation=None
    if selected['report']['absolute_gate']['passed'] and selected['numerical_gate_passed']:
        c=base.load_case(next(x for x in manifest['cases'] if x['split']=='validation'),source,config)
        pipeline.regional.attach(cases+[c],Path(config['regions']),pipeline.MANIFEST,config['native_admission_sha256'])
        c['response_graph']=final.context(response.prepare_graph(c,norm));prediction=response.predict(final,c,norm)
        baselines,_=pipeline.baselines(c,cases,norm);validation=pipeline.assess(prediction,c,norm,baselines)
        assert validation==io.read(root/'validation.json')
        with np.load(root/'validation-predictions.npz') as saved:
            np.testing.assert_array_equal(prediction,saved['prediction'])
            for k,v in baselines.items():np.testing.assert_array_equal(v,saved[k])
        compare_metrics(prediction,c['truth'][c['frames']],c['p_base'][c['frames']],c['p_ref'][c['frames']],c['weights'],norm,validation['model'])
    else:assert not list(root.glob('validation*'))
    assert done['validation_assets_loaded']==(validation is not None)
    assert done['validation_gate_passed']==(validation is not None and validation['conditional_reconstruction_gate_passed'])
    assert done['sources_unchanged'] and done['initial_unchanged'] and done['pressure_unchanged']
    assert not done['evaluation_assets_loaded'] and not list(source.rglob('*0143*'))
    binding={'contract_sha256':sha(root/'contract.json'),'normalization_sha256':sha(root/'normalization.json')}
    for row in history[1:]:
        directory=root/f"optimizer-{row['step']:04}";checkpoint=row['optimizer_checkpoint']
        assert checkpoint['roundtrip_exact'] and sha(directory/'state.json')==checkpoint['state_sha256'] and sha(directory/'tensors.npz')==checkpoint['tensor_sha256']
        path=root/f"model-{row['step']:04}.json";model=velocity.load_model(io.read(path))
        optimizer=torch.optim.LBFGS([p for p in model.parameters() if p.requires_grad],**training.SETTINGS)
        record=checkpoints.load(directory,path,model,optimizer,binding)
        state=next(iter(optimizer.state.values()))
        assert state['n_iter']==row['optimizer_iterations'] and state['func_evals']==row['closure_calls']
        assert record['tensor_bytes']==checkpoint['tensor_bytes'] and record['tensor_count']==checkpoint['tensor_count']
    replay=None
    if len(history)>=3:
        first,second=history[1:3];start_step=first['step'];end_step=second['step']
        path=root/f'model-{start_step:04}.json';model=velocity.load_model(io.read(path))
        optimizer=torch.optim.LBFGS([p for p in model.parameters() if p.requires_grad],**training.SETTINGS)
        checkpoints.load(root/f'optimizer-{start_step:04}',path,model,optimizer,binding)
        print('Replaying optimizer checkpoint',start_step,'through',end_step,flush=True)
        for step in range(start_step+1,end_step+1):
            model.train()
            def closure():
                optimizer.zero_grad(set_to_none=True)
                return training.objective_backward(model,contexts,cases)
            optimizer.step(closure)
        assert model.export()==io.read(root/f'model-{end_step:04}.json')
        target=velocity.load_model(model.export());other=torch.optim.LBFGS([p for p in target.parameters() if p.requires_grad],**training.SETTINGS)
        checkpoints.load(root/f'optimizer-{end_step:04}',root/f'model-{end_step:04}.json',target,other,binding)
        checkpoints.equal(optimizer.state_dict(),other.state_dict())
        replay={'from_step':start_step,'through_step':end_step,'model_exact':True,'optimizer_state_exact':True}
    return {'passed':True,'checkpoint_count':len(history)-1,'resume_replay':replay,'case_trajectories':count,'maximum_normalized_contraction_error':maximum,'independent_geometry_stages':stages,
            'changed_parameter_scalars':changed,'final_gate':history[-1]['absolute_gate'],'closure_calls':previous_calls,
            'validation':validation,'validation_assets_loaded':validation is not None,'evaluation_assets_loaded':False,'scientific_acceptance':False}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    torch.set_num_threads(4);torch.use_deterministic_algorithms(True)
    result={'analytic':analytic(),'checkpoints':checkpoint_checks(),'passed':True}
    if args.root:result['audit']=audit(args.root)
    result['wall_seconds']=time.monotonic()-start;io.save(args.output/'checks.json',result);print(result,flush=True)


if __name__=='__main__':main()
