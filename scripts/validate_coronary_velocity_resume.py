#!/usr/bin/env python3
"""Audit exact cross-run velocity continuation and all frozen scientific gates."""
import argparse
import copy
from pathlib import Path
import time
import numpy as np
import torch
import coronary_lbfgs_checkpoint as checkpoints
import coronary_velocity_response as velocity
import coronary_response_operator as response
import diagnose_coronary_representation as io
import resume_coronary_velocity as training
import train_coronary_boundary as pipeline
import train_coronary_response as base
import validate_coronary_response as operator
import validate_coronary_spatial as independent
from validate_coronary_velocity import analytic,reference_kernels,reference_objective
from validate_coronary_velocity_continuation import checkpoint_checks
from validate_coronary_representation import compare_metrics
from prepare_coronary_reference import sha


def resume_guards():
    contract={'schema':'hemo-coronary-velocity-continuation-v1','optimizer_settings':training.SETTINGS,
              'training_velocity_limit':training.LIMIT,'ordinary_tie_weight':training.TIE_WEIGHT}
    done={'sources_unchanged':True,'initial_unchanged':True,'pressure_unchanged':True,
          'validation_assets_loaded':False,'evaluation_assets_loaded':False}
    training.check_protocol(contract,done);checks=1
    for key,value in [('validation_assets_loaded',True),('evaluation_assets_loaded',True),('sources_unchanged',False),
                      ('initial_unchanged',False),('pressure_unchanged',False)]:
        try:training.check_protocol(contract,done|{key:value})
        except AssertionError:checks+=1
        else:raise AssertionError('invalid continuation provenance accepted')
    for key,value in [('schema','unknown'),('optimizer_settings',{}),('training_velocity_limit',.3),('ordinary_tie_weight',1.)]:
        try:training.check_protocol(contract|{key:value},done)
        except AssertionError:checks+=1
        else:raise AssertionError('changed continuation objective admitted')
    return {'checks':checks}


def audit(root):
    contract=io.read(root/'contract.json');selected=io.read(root/'selection.json');done=io.read(root/'completion.json')
    assert contract['optimizer_settings']==training.SETTINGS and contract['training_velocity_limit']==training.LIMIT and contract['ordinary_tie_weight']==training.TIE_WEIGHT
    for name in ['contract','normalization','model']:assert sha(root/(name+'.json'))==selected[name+'_sha256']
    for p,h in contract['sources_sha256'].items():assert sha(p)==h==sha(root/'sources'/Path(p).name)
    bound,config,manifest,source,cases,norm,initial,contexts=training.prepare(Path(contract['initial']))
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
    baseline=np.load(root/'prediction-0000.npz');maximum=0.;count=0;previous_calls=contract['optimizer_start_evaluations'];final_numerical=[]
    for row in history:
        step=row['step'];path=root/f'model-{step:04}.json';assert sha(path)==row['model_sha256']
        record=io.read(path);model=velocity.load_model(record);velocity.assert_frozen(model,reference)
        if step==0:
            assert record==initial.export() and row['optimizer_iterations']==contract['optimizer_start_iteration'] and row['closure_calls']==contract['optimizer_start_evaluations']
        else:assert row['closure_calls']>previous_calls and row['optimizer_iterations']==contract['optimizer_start_iteration']+step;previous_calls=row['closure_calls']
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
    assert done['closure_calls_this_run']==previous_calls-contract['optimizer_start_evaluations']
    assert done['optimizer_start_iteration']==contract['optimizer_start_iteration'] and done['optimizer_iterations']==contract['optimizer_start_iteration']+contract['steps']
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
    if len(history)>=2:
        first,second=history[:2];start_step=first['step'];end_step=second['step']
        path=root/f'model-{start_step:04}.json';model=velocity.load_model(io.read(path))
        optimizer=training.restore_optimizer(Path(contract['initial']),model)
        print('Replaying across source checkpoint boundary through local step',end_step,flush=True)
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
        replay={'source_iteration':contract['optimizer_start_iteration'],'from_step':start_step,'through_step':end_step,'model_exact':True,'optimizer_state_exact':True}
    return {'passed':True,'checkpoint_count':len(history)-1,'resume_replay':replay,'case_trajectories':count,'maximum_normalized_contraction_error':maximum,'independent_geometry_stages':stages,
            'changed_parameter_scalars':changed,'final_gate':history[-1]['absolute_gate'],'closure_calls':previous_calls,
            'validation':validation,'validation_assets_loaded':validation is not None,'evaluation_assets_loaded':False,'scientific_acceptance':False}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    torch.set_num_threads(4);torch.use_deterministic_algorithms(True)
    result={'analytic':analytic(),'checkpoints':checkpoint_checks(),'resume_guards':resume_guards(),'passed':True}
    if args.root:result['audit']=audit(args.root)
    result['wall_seconds']=time.monotonic()-start;io.save(args.output/'checks.json',result);print(result,flush=True)


if __name__=='__main__':main()
