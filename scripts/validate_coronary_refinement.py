#!/usr/bin/env python3
"""Audit full-batch refinement provenance, ordinary metrics and exported fields."""
import argparse
from pathlib import Path
import time

import numpy as np
import torch

import coronary_response_operator as response
import diagnose_coronary_representation as io
import refine_coronary_features as training
import train_coronary_boundary as pipeline
import train_coronary_response as base
import validate_coronary_response as operator
from prepare_coronary_reference import sha
from validate_coronary_finetune import independent_weights
from validate_coronary_representation import compare_metrics


def audit(root):
    contract=io.read(root/'contract.json');selection=io.read(root/'selection.json');done=io.read(root/'completion.json')
    history=io.read(root/'progress.json')
    for name in ['contract','normalization','model']:assert sha(root/(name+'.json'))==selection[name+'_sha256']
    for path,expected in contract['sources_sha256'].items():assert sha(path)==expected==sha(root/'sources'/Path(path).name)
    initial,binding,config,manifest,source,cases,norm,original=training.prepare()
    assert binding==contract['initial_sha256'] and norm==io.read(root/'normalization.json')
    steps=[0]+[x for x in range(1,contract['steps']+1) if x%contract['report_every']==0 or x==contract['steps']]
    assert [r['step'] for r in history]==steps
    weights={}
    for case in cases:
        weights[case['case']]=independent_weights(case,norm,.1)
        np.testing.assert_allclose(weights[case['case']],case['loss_weight'],rtol=2e-7,atol=1e-12)
    count=0;prior_calls=0;prior_iterations=0
    for row in history:
        path=root/f"prediction-{row['step']:04}.npz";assert sha(path)==row['predictions_sha256']
        predictions=np.load(path);losses=[];values=[]
        if row['step']:
            assert row['closure_calls']==row['optimizer_evaluations']>=row['step']
            assert row['closure_calls']>=prior_calls and prior_iterations<=row['optimizer_iterations']<=row['step']
            prior_calls=row['closure_calls'];prior_iterations=row['optimizer_iterations']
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
                np.testing.assert_array_equal(pred,np.load(training.INITIAL/initial['selected']/'prediction-0000.npz')[case['case']])
            count+=1
        np.testing.assert_allclose(row['training_score'],np.mean(losses),rtol=3e-7,atol=1e-12)
        v=max(m['velocity_relative_l2'] for m in values);p=max(m['pressure_difference_relative_l2'] for m in values)
        assert row['absolute_gate']=={'maximum_velocity_relative_l2':v,'maximum_pressure_difference_relative_l2':p,
                                     'maximum_threshold_ratio':max(v/.2,p/.3),'passed':v<.2 and p<.3}
        assert row['training_gate_passed']==row['absolute_gate']['passed']
    assert selection['selected_step']==done['selected_step']==contract['steps'] and selection['report']==history[-1]
    assert done['closure_calls']==prior_calls and done['optimizer_iterations']==prior_iterations
    record=io.read(root/'model.json');model=response.load_model(record);parity=[];changed={}
    for name,value in model.state_dict().items():
        before=original.state_dict()[name];assert value.shape==before.shape
        changed[name]=int(torch.count_nonzero(value!=before))
    with np.load(root/f"prediction-{contract['steps']:04}.npz") as saved:
        for case in cases:
            np.testing.assert_array_equal(response.predict(model,case,norm),saved[case['case']])
            a,b,stages=operator.reference_kernels(record,case['response_graph'])
            with torch.inference_mode():
                kernels=model.kernels(case['response_graph']);raw=model(case['response_graph'],*case['response_conditions']).numpy()
            np.testing.assert_array_equal(a,kernels[0]);np.testing.assert_array_equal(b,kernels[1])
            reference=operator.explicit_contraction(a.numpy(),b.numpy(),*(x.numpy() for x in case['response_conditions']))
            np.testing.assert_allclose(raw,reference,rtol=3e-5,atol=2e-5)
            parity.append({'case':case['case'],'replay_exact':True,'kernels_exact':True,'independent_geometry_stages':stages,
                           'contraction_f64_max_absolute_error':float(np.max(np.abs(raw-reference)))})
    validation=None
    if history[-1]['absolute_gate']['passed']:
        assert selection['created_unix_ns']<done['finished_unix_ns']
        case=base.load_case(next(x for x in manifest['cases'] if x['split']=='validation'),source,config)
        pipeline.regional.attach(cases+[case],Path(config['regions']),pipeline.MANIFEST,config['native_admission_sha256'])
        case['response_graph']=response.prepare_graph(case,norm)
        pred=response.predict(model,case,norm);baselines,_=pipeline.baselines(case,cases,norm)
        validation=pipeline.assess(pred,case,norm,baselines);assert validation==io.read(root/'validation.json')
        saved=np.load(root/'validation-predictions.npz');np.testing.assert_array_equal(pred,saved['prediction'])
        for name,value in baselines.items():np.testing.assert_array_equal(value,saved[name])
        assert done['validation_gate_passed']==validation['conditional_reconstruction_gate_passed']
    else:assert not list(root.glob('validation*')) and not done['validation_gate_passed']
    assert done['validation_assets_loaded']==(validation is not None)
    assert not done['evaluation_assets_loaded'] and not list(source.rglob('*0143*'))
    assert all(sha(p)==h for p,h in contract['sources_sha256'].items())
    return {'reported_case_trajectories_checked':count,'closure_calls':prior_calls,'optimizer_iterations':prior_iterations,
            'changed_parameter_scalars':changed,'final_cases':history[-1]['cases'],'absolute_gate':history[-1]['absolute_gate'],
            'parity':parity,'validation_assets_loaded':validation is not None,'validation':validation,
            'evaluation_assets_loaded':False,'scientific_acceptance':False}


def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--root',type=Path);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();args.output.mkdir(parents=True,exist_ok=False)
    torch.set_num_threads(4);torch.use_deterministic_algorithms(True);started=time.monotonic()
    result={'operator':operator.analytic_checks(),'script_sha256':sha(__file__)}
    if args.root:result['audit']=audit(args.root)
    result.update(passed=True,wall_seconds=time.monotonic()-started);io.save(args.output/'checks.json',result)
    print({'passed':True,'operator':result['operator'],'wall_seconds':result['wall_seconds']},flush=True)


if __name__=='__main__':main()
