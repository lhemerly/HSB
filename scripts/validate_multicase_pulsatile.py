#!/usr/bin/env python3
"""Independent provenance, geometry split, scaling, metric and trajectory audit."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree


def sha(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def read(path):return json.loads(path.read_text())


def save(path,value):
    with path.open('x') as stream:json.dump(value,stream,indent=2,allow_nan=False);stream.write('\n')


def equal(a,b):np.testing.assert_allclose(a,b,rtol=2e-14,atol=2e-14)


def sample(folder,item,settings):
    meta=read(folder/'sample.json');arrays=np.load(folder/'sample.npz',allow_pickle=False)
    assert sha(folder/'sample.npz')==meta['sample_sha256']
    assert meta['case']==item['case'] and meta['split']==item['split']
    assert meta['source_sha256']==item['sha256'] and meta['source_bytes']==item['bytes']
    xyz=arrays['positions'];state=arrays['state'];edges=arrays['edges'];ids=arrays['source_point_indices']
    n=settings['nodes'];assert xyz.shape==(n,3) and state.shape==(80,n,4)
    assert np.isfinite(xyz).all() and np.isfinite(state).all()
    assert len(np.unique(xyz,axis=0))==n
    seed=int.from_bytes(hashlib.sha256(f'20261026:{item["case"]}'.encode()).digest()[:8],'little')
    assert seed==meta['sampling_seed']
    expected_ids=np.sort(np.random.default_rng(seed).choice(meta['source_node_count'],n,replace=False))
    np.testing.assert_array_equal(ids,expected_ids)
    _,neighbors=cKDTree(xyz.astype(np.float64)).query(xyz,k=settings['neighbors']+1,workers=1)
    pairs={(i,int(j)) for i,row in enumerate(neighbors) for j in row if i!=j}
    pairs|={(b,a) for a,b in pairs}
    np.testing.assert_array_equal(edges,np.array(sorted(pairs),dtype=np.int64))
    assert meta['sample_nodes']==n and meta['edges']==len(edges) and meta['frames']==80
    return {k:arrays[k] for k in arrays.files}


def metrics(actual,truth,norm):
    d=actual.astype(np.float64)-truth.astype(np.float64)
    return {'normalized_state_mse':float(np.mean((d/np.array(norm['state_std']))**2)),
            'velocity_vector_relative_l2':float(np.sqrt(np.sum(d[...,:3]**2)/np.sum(truth[...,:3]**2))),
            'velocity_component_rmse_source_units':float(np.sqrt(np.mean(d[...,:3]**2))),
            'pressure_rmse_source_units':float(np.sqrt(np.mean(d[...,3]**2))),
            'pressure_fluctuation_relative_l2':float(np.sqrt(np.sum(d[...,3]**2)/np.sum((truth[...,3]-norm['state_mean'][3])**2)))}


def reference(folder,arrays,norm,model_digest,case):
    state=arrays['state'].astype(np.float64);xyz=arrays['positions'];edges=arrays['edges']
    local=read(folder/'normalization.json');report=read(folder/'evaluation.json');manifest=read(folder/'reference.json')
    assert sha(folder/'model.json')==model_digest==manifest['model_sha256']
    assert sha(folder/'evaluation.json')==manifest['evaluation_sha256']
    assert manifest['case']==case and report['case']==case and report['complete']
    for key in norm:
        if key!='position_center':assert local[key]==norm[key],key
    equal(local['position_center'],xyz.astype(np.float64).mean(axis=0))
    source=read(folder/'rollout-input.json')
    assert source['initial_snapshot_index']==1 and source['steps']==78
    assert source['schema']=='hemo-mgn-source-ordinal-rollout-v1'
    assert source['source_units']=='unverified_publisher_units' and source['formulation']=='second_difference'
    for key,value in source['normalization'].items():assert value==local[key]
    for key,value in [('positions',xyz),('directed_edges',edges),('previous',state[0]),('current',state[1])]:
        np.testing.assert_array_equal(source[key],value)
    predictions=np.load(folder/'predictions.npz',allow_pickle=False);truth=state[2:80]
    np.testing.assert_array_equal(predictions['truth'],truth)
    predictions_to_check={
        'one_step':predictions['teacher_forced_prediction'],'rollout':predictions['rollout_prediction'],
        'one_step_persistence':state[1:79],'one_step_linear_extrapolation':2*state[1:79]-state[:78],
        'rollout_persistence':np.broadcast_to(state[1],truth.shape),
        'rollout_linear_extrapolation':state[1]+np.arange(1,79)[:,None,None]*(state[1]-state[0])}
    for name,values in predictions_to_check.items():
        assert values.shape==truth.shape and np.isfinite(values).all()
        for key,value in metrics(values,truth,norm).items():equal(report[name][key],value)
    equal(report['selection_score'],report['one_step']['normalized_state_mse']+report['rollout']['normalized_state_mse'])
    all_pass=True
    for horizon in ['one_step','rollout']:
        for key in ['velocity_component_rmse_source_units','pressure_rmse_source_units']:
            passed=report[horizon][key]<min(report[horizon+'_persistence'][key],report[horizon+'_linear_extrapolation'][key])
            assert report[horizon+'_beats_both_baselines'][key]==passed
            all_pass=all_pass and passed
    assert report['beats_both_baselines_for_both_fields_and_horizons']==all_pass
    graph=read(folder/'graph.json');n=len(xyz);current=state[1];previous=state[0]
    temporal=np.broadcast_to([1/79,np.sin(2*np.pi/80),np.cos(2*np.pi/80)],(n,3))
    features=np.concatenate([(current-local['state_mean'])/local['state_std'],
        (xyz.astype(np.float64)-local['position_center'])/local['position_scale'],temporal,
        (current-previous-local['increment_mean'])/local['increment_std']],axis=1).astype(np.float32)
    np.testing.assert_array_equal(np.array(graph['nodes']['values'],dtype=np.float32).reshape(n,14),features)
    for stage in manifest['trace']:
        assert sha(folder/stage['file'])==stage['sha256']
        assert (folder/stage['file']).stat().st_size==4*np.prod(stage['shape'])
    return report


def audit(fit,evaluation,output):
    manifest=read(Path('scripts/pulsatile-multicase-assets.json'));config=read(fit/'training-config.json')
    selection=read(fit/'selection.json');norm=read(fit/'normalization.json');history=read(fit/'progress.json')
    assert sha(Path('scripts/pulsatile-multicase-assets.json'))==config['manifest_sha256']
    assert sha(fit/'train_script.py')==config['script_sha256']==sha(Path('scripts/train_multicase_pulsatile.py'))
    for name,digest in config['dependencies_sha256'].items():assert sha(Path('scripts')/name)==digest
    for name,key in [('model.json','model_sha256'),('normalization.json','normalization_sha256'),('training-config.json','training_config_sha256'),('validation-reference/evaluation.json','validation_report_sha256')]:
        assert sha(fit/name)==selection[key]
    assert config['training_cases']==['stable_0','stable_1'] and config['validation_cases']==['stable_4']
    assert not config['evaluation_tensors_loaded'] and not selection['evaluation_tensors_loaded']
    assert set(p.name for p in (fit/'cases').iterdir())=={'stable_0','stable_1','stable_4'}
    roles={item['case']:item['split'] for item in manifest['files']}
    assert roles=={'stable_0':'train','stable_1':'train','stable_4':'validation','stable_3':'evaluation'}
    samples={item['case']:sample(fit/'cases'/item['case'],item,config['settings']) for item in manifest['files'] if item['split']!='evaluation'}
    training=np.concatenate([samples[key]['state'].astype(np.float64) for key in config['training_cases']],axis=1)
    for name,values in [('state',training),('increment',training[1:79]-training[:78]),('output',training[2:80]-2*training[1:79]+training[:78])]:
        equal(norm[name+'_mean'],values.mean(axis=(0,1)));equal(norm[name+'_std'],values.std(axis=(0,1)))
    equal(norm['position_scale'],np.mean([np.ptp(samples[k]['positions'].astype(np.float64),axis=0).max() for k in config['training_cases']]))
    assert norm['fit_cases']==config['training_cases'] and norm['fit_state_frames']==list(range(80))
    assert norm['fit_output_transition_start_indices']==norm['fit_past_increment_end_indices']==list(range(1,79))
    expected_starts=list(range(1,80-config['settings']['horizon']))
    assert config['sampled_rollout_start_candidates']==expected_starts
    assert sorted({i+j for i in expected_starts for j in range(config['settings']['horizon'])})==config['training_transition_starts']==list(range(1,79))
    best=min((row for row in history if row['validation']['complete']),key=lambda row:row['validation']['selection_score'])
    assert best['step']==selection['selected_step'] and best['validation']['selection_score']==selection['selection_score']
    assert selection['training_updated_weights']==(selection['selected_step']>0)
    expected_steps=[0]+[s for s in range(1,config['settings']['steps']+1) if s%config['settings']['validate_every']==0 or s==config['settings']['steps']]
    assert [row['step'] for row in history]==expected_steps
    validation=reference(fit/'validation-reference',samples['stable_4'],norm,selection['model_sha256'],'stable_4')
    equal(validation['selection_score'],selection['selection_score'])
    start=read(evaluation/'evaluation-start.json')
    assert start['selection_sha256']==sha(fit/'selection.json') and start['model_sha256']==selection['model_sha256']
    assert start['tensor_loading_started_unix_ns']>selection['created_unix_ns']
    item=next(x for x in manifest['files'] if x['split']=='evaluation')
    heldout=sample(evaluation/'case',item,config['settings'])
    result=reference(evaluation/'reference',heldout,norm,selection['model_sha256'],'stable_3')
    assert result['selection_sha256']==sha(fit/'selection.json') and result['selected_step']==selection['selected_step']
    assert result['geometry_held_out_from_training_and_selection'] and result['same_synthetic_generator']
    assert not any(result[k] for k in ['independent_patient_validation','physical_time_resolved','si_mapping_verified','full_system_complete'])
    report={'passed':True,'scope':'Artifact audit of fixed geometry split, training-only scaling, frozen selection and independently recomputed metrics',
        'case_roles':roles,'source_node_counts':{k:read((evaluation/'case' if k=='stable_3' else fit/'cases'/k)/'sample.json')['source_node_count'] for k in roles},
        'selected_step':selection['selected_step'],'training_updated_weights':selection['training_updated_weights'],
        'selection_sha256':sha(fit/'selection.json'),'heldout_report_sha256':sha(evaluation/'reference/evaluation.json'),
        'validation_baseline_gate':validation['beats_both_baselines_for_both_fields_and_horizons'],
        'evaluation_baseline_gate':result['beats_both_baselines_for_both_fields_and_horizons'],
        'scientific_acceptance':False,'full_system_complete':False}
    save(output,report);print(json.dumps(report))


def compare(reference_folder,native,output):
    info=read(native/'native.json');norm=read(reference_folder/'normalization.json')
    expected=np.load(reference_folder/'predictions.npz',allow_pickle=False)['rollout_prediction']
    values=np.fromfile(native/'frames.f64',dtype='<f8')
    assert list(expected.shape)==info['shape'] and values.size==expected.size
    assert info['source_units']=='unverified_publisher_units' and not info['physical_time_resolved']
    assert info['maximum_repeat_difference']==0.
    values=values.reshape(expected.shape);assert np.isfinite(values).all()
    difference=values-expected;scaled=difference/np.array(norm['state_std'])
    maximum=float(np.abs(scaled).max());rmse=float(np.sqrt(np.mean(scaled**2)))
    assert maximum<=1e-4 and rmse<=2e-5,(maximum,rmse)
    report={'passed':True,'scope':'78-step native versus PyTorch numerical parity; not scientific model accuracy',
        'native':info,'frames':expected.shape[0],'nodes':expected.shape[1],
        'channel_maximum_absolute_difference_source_units':np.abs(difference).max(axis=(0,1)).tolist(),
        'maximum_difference_over_training_state_std':maximum,'rmse_over_training_state_std':rmse,
        'acceptance':{'maximum_difference_over_training_state_std':1e-4,'rmse_over_training_state_std':2e-5,'exact_repeats':True},
        'native_values_sha256':sha(native/'frames.f64'),'python_predictions_sha256':sha(reference_folder/'predictions.npz'),
        'full_system_complete':False,'scientific_accuracy_evaluation':False}
    save(output,report)
    print(json.dumps({'passed':True,'backend':info['backend'],'maximum_scaled_difference':maximum,'rmse_scaled_difference':rmse}))


def main():
    parser=argparse.ArgumentParser(description=__doc__);commands=parser.add_subparsers(dest='command',required=True)
    a=commands.add_parser('audit');a.add_argument('fit',type=Path);a.add_argument('evaluation',type=Path);a.add_argument('output',type=Path)
    c=commands.add_parser('compare');c.add_argument('reference',type=Path);c.add_argument('native',type=Path);c.add_argument('output',type=Path)
    args=parser.parse_args()
    if args.command=='audit':audit(args.fit,args.evaluation,args.output)
    else:compare(args.reference,args.native,args.output)


if __name__=='__main__':main()
