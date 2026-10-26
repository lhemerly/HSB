#!/usr/bin/env python3
"""Independent geometry descriptors, residual kernels and matched-fit audit."""
import argparse
import copy
import math
from pathlib import Path
import time

import numpy as np
import torch

import coronary_spatial_response as spatial
import coronary_response_operator as original
import diagnose_coronary_representation as io
import train_coronary_spatial as training
import train_coronary_boundary as pipeline
import train_coronary_response as base
import validate_coronary_response as operator
from meshgraphnet_reference import evaluate, matrix, SCHEMA
from prepare_coronary_reference import sha
from validate_coronary_finetune import independent_weights
from validate_coronary_representation import compare_metrics


def descriptor(nodes, mode):
    rows=[]
    for node in nodes:
        values=list(map(float,node))
        for fn in [math.sin,math.cos]:
            for channel in [0,1,2,6,7]:
                for frequency in [1,2,4,8,16,32]:
                    values.append(fn(float(node[channel])*(2*math.pi*frequency)) if mode=='fourier' else 0.)
        rows.append(values)
    return np.array(rows,dtype=np.float32)


def reference_context(record, graph):
    base_record=record['base']; stages=[]
    g={'schema':SCHEMA,'nodes':matrix(graph['nodes']),'edge_sets':[{'name':'mesh_and_boundary','edges':graph['edges'].tolist(),'features':matrix(graph['attributes'])}]}
    evaluate(base_record['geometry'],g,lambda name,value:stages.append(value.detach().clone()))
    latent=stages[-1];n=graph['n'];ports=graph['outlet_slots'];index=graph['port_edge_index'];pairs=graph['index'][index]
    joined=torch.cat([latent[pairs[:,1]],latent[pairs[:,0]],graph['attributes'][index]],dim=1)
    local=torch.from_numpy(descriptor(graph['nodes'].numpy(),record['feature_mode']))
    point=torch.cat([latent[:n],local[:n]],dim=1)
    return {'flow_base':operator.mlp(base_record['flow_decoder'],latent[:n]).reshape(n,6,4),
            'pressure_base':operator.mlp(base_record['pressure_decoder'],joined).reshape(n,ports,3,4),
            'flow_input':point,'pressure_input':torch.cat([point[pairs[:,1]],latent[pairs[:,0]],graph['attributes'][index]],dim=1)},len(stages)


def reference_kernels(record, context):
    n=len(context['flow_base']);ports=context['pressure_base'].shape[1]
    flow=operator.mlp(record['flow_decoder'],context['flow_input']).reshape(n,6,4)+context['flow_base']
    pressure=operator.mlp(record['pressure_decoder'],context['pressure_input']).reshape(n,ports,3,4)+context['pressure_base']
    return flow,pressure


def analytic():
    torch.manual_seed(83);case,norm=operator.fixture();graph=original.prepare_graph(case,norm)
    baseline=original.ResponseModel(8,2).eval();record=baseline.export();checks=0
    for mode in spatial.MODES:
        model=spatial.SpatialResponse(record,mode,16).eval();context=model.context(graph)
        expected,stages=reference_context(model.export(),graph)
        for key,value in expected.items():np.testing.assert_allclose(context[key],value,rtol=2e-7,atol=2e-7);checks+=1
        encoded=spatial.descriptor(graph['nodes'].numpy(),mode)
        np.testing.assert_array_equal(encoded[:,:22],graph['nodes']);assert np.max(np.abs(encoded[:,22:]))<=1;checks+=2
        if mode=='plain':np.testing.assert_array_equal(encoded[:,22:],np.zeros((len(encoded),60)));checks+=1
        condition=original.conditions(case,norm)
        with torch.inference_mode():
            kernels=model.kernels(context);a,b=reference_kernels(model.export(),context)
            np.testing.assert_array_equal(a,kernels[0]);np.testing.assert_array_equal(b,kernels[1]);checks+=2
            raw=model(context,*condition)
            mathematical=operator.explicit_contraction(a.numpy(),b.numpy(),*(x.numpy() for x in condition))
            np.testing.assert_allclose(raw,mathematical,rtol=3e-5,atol=2e-5);checks+=1
            restored=spatial.load_model(model.export())
            np.testing.assert_array_equal(raw,restored(restored.context(graph),*condition));checks+=1
            zero=model(context,torch.zeros_like(condition[0]),torch.zeros_like(condition[1]))
            np.testing.assert_array_equal(zero,np.zeros(zero.shape));checks+=1
        changed=copy.deepcopy(case);offset=np.arange(8)*213.5
        changed['outlet_pressure']+=offset[:,None];changed['p_ref']+=offset
        for a,b in zip(condition,original.conditions(changed,norm),strict=True):np.testing.assert_array_equal(a,b);checks+=1
        changed=copy.deepcopy(case);changed['truth']=np.full((8,5,4),1e30);changed['regions']=['ignored'];changed['case']='ignored'
        changed['speed']*=12;changed['outlet_pressure']*=3
        other=model.context(original.prepare_graph(changed,norm))
        for key in expected:np.testing.assert_array_equal(context[key],other[key]);checks+=1
        shifted=copy.deepcopy(case);shift=np.array([.2,-.1,.3])
        shifted['positions']+=shift;shifted['geometry']['port_centroids_source']+=shift/.01
        shifted_graph=original.prepare_graph(shifted,norm)
        np.testing.assert_allclose(spatial.descriptor(shifted_graph['nodes'].numpy(),mode),encoded,rtol=3e-5,atol=3e-5);checks+=1
        before=model.base.export();model.zero_response()
        with torch.inference_mode():np.testing.assert_array_equal(model(context,*condition),baseline(graph,*condition));checks+=1
        model.train();value=model(context,*condition).square().mean();value.backward()
        assert all(p.grad is None for p in model.base.parameters());checks+=1
        assert all(p.grad is not None and torch.isfinite(p.grad).all() for p in [*model.flow_decoder.parameters(),*model.pressure_decoder.parameters()]);checks+=1
        with torch.no_grad():
            for p in model.parameters():
                if p.requires_grad:p.add_(p.grad,alpha=-.01)
        assert model.base.export()==before;checks+=1
        bad=copy.deepcopy(context);bad['base_fingerprint']='wrong'
        bad_mode=copy.deepcopy(context);bad_mode['mode']='plain' if mode=='fourier' else 'fourier'
        for data in [bad,bad_mode]:
            try:model.kernels(data)
            except AssertionError:checks+=1
            else:raise AssertionError('unbound context admitted')
    exported=model.export();exported['frequencies'][0]=99;assert spatial.FREQUENCIES==[1,2,4,8,16,32];checks+=1
    for key,replacement in [('schema','unknown'),('feature_mode','unknown'),('frequencies',[1]),('channels',[0]),('descriptor_convention','unknown')]:
        value=model.export();value[key]=replacement
        try:spatial.load_model(value)
        except AssertionError:checks+=1
        else:raise AssertionError('unknown spatial model admitted')
    for nodes,mode in [(np.zeros((2,21),np.float32),'plain'),(np.zeros((2,22),np.float64),'plain'),
                       (np.full((2,22),np.nan,np.float32),'fourier'),(np.zeros((2,22),np.float32),'unknown')]:
        try:spatial.descriptor(nodes,mode)
        except AssertionError:checks+=1
        else:raise AssertionError('malformed descriptor admitted')
    return {'spatial_checks':checks,'independent_geometry_stages':stages,'operator':operator.analytic_checks()}


def audit(root):
    contract=io.read(root/'contract.json');selection=io.read(root/'selection.json');done=io.read(root/'completion.json')
    for name in ['contract','normalization','model']:assert sha(root/(name+'.json'))==selection[name+'_sha256']
    assert contract['arms']==spatial.MODES and contract['frequencies']==spatial.FREQUENCIES and contract['channels']==spatial.CHANNELS
    for path,expected in contract['sources_sha256'].items():assert sha(path)==expected==sha(root/'sources'/Path(path).name)
    initial,binding,config,manifest,source,cases,norm,record=training.prepare()
    assert binding==contract['initial_sha256'] and norm==io.read(root/'normalization.json')
    assert sha(root/'initial-model.json')==selection['initial_model_sha256']
    template=io.read(root/'initial-model.json');assert template['base']==record and template['feature_mode']=='plain'
    graphs={c['case']:c['response_graph'] for c in cases};cache_records=io.read(root/'contexts.json')
    rng=np.random.default_rng(contract['seed']);schedule=[]
    while len(schedule)<contract['steps_per_arm']:schedule.extend(rng.permutation(len(cases)).tolist())
    assert selection['case_schedule']==schedule[:contract['steps_per_arm']]
    weights={c['case']:independent_weights(c,norm,.1) for c in cases};results={};count=0
    for mode in spatial.MODES:
        directory=root/mode;endpoint=selection['endpoints'][mode]
        assert sha(directory/'model.json')==endpoint['model_sha256']
        assert sha(directory/'initial-model.json')==endpoint['initial_model_sha256']
        initial_record=io.read(directory/'initial-model.json');expected_initial=copy.deepcopy(template);expected_initial['feature_mode']=mode
        assert initial_record==expected_initial
        initial_model=spatial.load_model(initial_record);initial_model.zero_response();assert initial_model.export()==initial_record
        model_record=io.read(directory/'model.json');assert model_record['base']==record and model_record['feature_mode']==mode
        model=spatial.load_model(model_record);contexts={};stages_by_case={}
        for case,item in zip(cases,cache_records[mode],strict=True):
            assert item['case']==case['case'];path=directory/'contexts'/(case['case']+'.npz');assert sha(path)==item['sha256']
            context=model.context(graphs[case['case']]);contexts[case['case']]=context
            assert item['base_fingerprint']==context['base_fingerprint']
            saved=np.load(path);expected,stages=reference_context(model_record,graphs[case['case']]);stages_by_case[case['case']]=stages
            for key,value in expected.items():
                np.testing.assert_array_equal(saved[key],context[key]);np.testing.assert_allclose(saved[key],value,rtol=2e-7,atol=2e-7)
            np.testing.assert_allclose(case['loss_weight'],weights[case['case']],rtol=2e-7,atol=1e-12)
        history=io.read(directory/'progress.json')
        steps=[0]+[i for i in range(1,contract['steps_per_arm']+1) if i%contract['report_every']==0 or i==contract['steps_per_arm']]
        assert [r['step'] for r in history]==steps and endpoint['report']==history[-1]
        for row in history:
            path=directory/f"prediction-{row['step']:04}.npz";assert sha(path)==row['predictions_sha256']
            predictions=np.load(path);losses=[];values=[]
            for case,metric in zip(cases,row['cases'],strict=True):
                assert metric['case']==case['case'];pred=predictions[case['case']];truth=case['truth'][case['frames']]
                pref=case['p_ref'][case['frames']];pbase=case['p_base'][case['frames']]
                compare_metrics(pred,truth,pbase,pref,case['weights'],norm,metric['metrics']['global'])
                for region in case['regions']:compare_metrics(pred,truth,pbase,pref,region['weights'],norm,metric['metrics']['regions'][region['name']])
                error=(pred-truth)/np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
                loss=np.sum(error**2*weights[case['case']][None])/(4*len(error))
                np.testing.assert_allclose(loss,metric['loss'],rtol=3e-7,atol=1e-12);losses.append(loss)
                metrics=[metric['metrics']['global'],*metric['metrics']['regions'].values()];values.extend(metrics)
                assert metric['training_gate_passed']==all(m['velocity_relative_l2']<.2 and m['pressure_difference_relative_l2']<.3 for m in metrics)
                if row['step']==0:
                    np.testing.assert_array_equal(pred,np.load(training.INITIAL/f"prediction-{initial['selected_step']:04}.npz")[case['case']])
                    case['response_graph']=contexts[case['case']]
                    np.testing.assert_array_equal(original.predict(initial_model,case,norm),pred)
                count+=1
            np.testing.assert_allclose(row['training_score'],np.mean(losses),rtol=3e-7,atol=1e-12)
            v=max(m['velocity_relative_l2'] for m in values);p=max(m['pressure_difference_relative_l2'] for m in values)
            assert row['absolute_gate']=={'maximum_velocity_relative_l2':v,'maximum_pressure_difference_relative_l2':p,'maximum_threshold_ratio':max(v/.2,p/.3),'passed':v<.2 and p<.3}
            assert row['training_gate_passed']==row['absolute_gate']['passed']
        parity=[]
        with np.load(directory/f"prediction-{contract['steps_per_arm']:04}.npz") as saved:
            for case in cases:
                case['response_graph']=contexts[case['case']]
                np.testing.assert_array_equal(original.predict(model,case,norm),saved[case['case']])
                a,b=reference_kernels(model_record,case['response_graph'])
                with torch.inference_mode():kernels=model.kernels(case['response_graph']);raw=model(case['response_graph'],*case['response_conditions']).numpy()
                np.testing.assert_array_equal(a,kernels[0]);np.testing.assert_array_equal(b,kernels[1])
                expected=operator.explicit_contraction(a.numpy(),b.numpy(),*(x.numpy() for x in case['response_conditions']))
                np.testing.assert_allclose(raw,expected,rtol=3e-5,atol=2e-5)
                parity.append({'case':case['case'],'base_geometry_stages':stages_by_case[case['case']],
                               'replay_exact':True,'kernels_exact':True,'contraction_f64_max_absolute_error':float(np.max(np.abs(raw-expected)))})
        results[mode]={'absolute_gate':history[-1]['absolute_gate'],'training_score':history[-1]['training_score'],
                       'final_cases':history[-1]['cases'],'parity':parity,
                       'trainable_parameters':sum(p.numel() for p in model.parameters() if p.requires_grad),
                       'frozen_parameters':sum(p.numel() for p in model.parameters() if not p.requires_grad)}
    passing=[n for n,r in results.items() if r['absolute_gate']['passed']]
    chosen=min(passing or spatial.MODES,key=lambda n:(results[n]['training_score'],n))
    assert selection['selected']==done['selected']==chosen and sha(root/'model.json')==sha(root/chosen/'model.json')
    validation=None
    if results[chosen]['absolute_gate']['passed']:
        assert selection['created_unix_ns']<done['finished_unix_ns'];model=spatial.load_model(io.read(root/'model.json'))
        case=base.load_case(next(x for x in manifest['cases'] if x['split']=='validation'),source,config)
        pipeline.regional.attach(cases+[case],Path(config['regions']),pipeline.MANIFEST,config['native_admission_sha256'])
        case['response_graph']=model.context(original.prepare_graph(case,norm))
        pred=original.predict(model,case,norm);baselines,_=pipeline.baselines(case,cases,norm)
        validation=pipeline.assess(pred,case,norm,baselines);assert validation==io.read(root/'validation.json')
        saved=np.load(root/'validation-predictions.npz');np.testing.assert_array_equal(pred,saved['prediction'])
        for name,value in baselines.items():np.testing.assert_array_equal(value,saved[name])
        assert done['validation_gate_passed']==validation['conditional_reconstruction_gate_passed']
    else:assert not list(root.glob('validation*')) and not done['validation_gate_passed']
    assert done['validation_assets_loaded']==(validation is not None)
    assert not done['evaluation_assets_loaded'] and not list(source.rglob('*0143*'))
    assert all(sha(p)==h for p,h in contract['sources_sha256'].items())
    return {'selected':chosen,'reported_case_trajectories_checked':count,'arms':results,
            'validation_assets_loaded':validation is not None,'validation':validation,
            'evaluation_assets_loaded':False,'scientific_acceptance':False}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=False)
    torch.set_num_threads(4);torch.use_deterministic_algorithms(True);started=time.monotonic()
    result={'analytic':analytic(),'script_sha256':sha(__file__)}
    if args.root:result['audit']=audit(args.root)
    result.update(passed=True,wall_seconds=time.monotonic()-started);io.save(args.output/'checks.json',result)
    print({'passed':True,'analytic':result['analytic'],'wall_seconds':result['wall_seconds']},flush=True)


if __name__=='__main__':main()
