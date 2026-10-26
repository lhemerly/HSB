#!/usr/bin/env python3
"""Audit geometry-only phase inputs, training-only baselines and native parity."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree
from validate_multicase_pulsatile import sample as audit_sample


def sha(path):
    with path.open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def read(path):return json.loads(path.read_text())


def equal(a,b):np.testing.assert_allclose(a,b,rtol=2e-14,atol=2e-14)


def save(path,value):
    with path.open('x') as stream:json.dump(value,stream,indent=2,allow_nan=False);stream.write('\n')


def old_sample(item):
    assert sha(Path(item['sample_path']))==item['sample_sha256']
    assert sha(Path(item['sample_metadata_path']))==item['sample_metadata_sha256']
    meta=read(Path(item['sample_metadata_path']))
    # The immutable original role remains in the old metadata. New experiment
    # roles are recorded separately; stable_3 is now observed development data.
    original_item=item|{'split':meta['split']}
    return audit_sample(Path(item['sample_path']).parent,original_item,{'nodes':2048,'neighbors':6})


def metrics(prediction,truth,norm):
    delta=prediction.astype(np.float64)-truth.astype(np.float64)
    return {'normalized_state_mse':float(np.mean((delta/norm['output_std'])**2)),
            'velocity_vector_relative_l2':float(np.sqrt(np.sum(delta[...,:3]**2)/np.sum(truth[...,:3]**2))),
            'velocity_component_rmse_source_units':float(np.sqrt(np.mean(delta[...,:3]**2))),
            'pressure_rmse_source_units':float(np.sqrt(np.mean(delta[...,3]**2))),
            'pressure_fluctuation_relative_l2':float(np.sqrt(np.sum(delta[...,3]**2)/np.sum((truth[...,3]-norm['output_mean'][3])**2)))}


def reference(folder,case,sample,training,norm,model_digest):
    report=read(folder/'evaluation.json');record=read(folder/'reference.json');source=read(folder/'phase-input.json')
    assert read(folder/'normalization.json')==norm
    assert sha(folder/'model.json')==model_digest==record['model_sha256']
    assert sha(folder/'evaluation.json')==record['evaluation_sha256']
    assert record['case']==report['case']==case and record['snapshot_index']==10 and report['frames']==80
    assert not any(report[k] for k in ['field_inputs','true_initial_fields_required','physical_time_resolved','variable_boundary_conditions_validated','independent_patient_validation','scientific_acceptance','full_system_complete'])
    assert set(source)=={'schema','source_units','normalization','positions','directed_edges','snapshot_indices'}
    assert source['schema']=='hemo-mgn-source-phase-v1' and source['source_units']=='unverified_publisher_units'
    assert source['snapshot_indices']==list(range(80))
    assert source['normalization']=={k:norm[k] for k in ['output_mean','output_std','position_scale']}
    for key,value in [('positions',sample['positions']),('directed_edges',sample['edges'])]:np.testing.assert_array_equal(source[key],value)
    xyz=sample['positions'].astype(np.float64);centered=(xyz-xyz.mean(axis=0))/norm['position_scale'];extent=np.ptp(xyz,axis=0)/norm['position_scale']
    n=len(xyz);temporal=[10/79]
    for frequency in range(1,5):temporal.extend([np.sin(2*np.pi*frequency*10/80),np.cos(2*np.pi*frequency*10/80)])
    features=np.concatenate([centered,np.broadcast_to(extent,(n,3)),np.broadcast_to(temporal,(n,9))],axis=1).astype(np.float32)
    graph=read(folder/'graph.json');np.testing.assert_array_equal(np.array(graph['nodes']['values'],dtype=np.float32).reshape(n,15),features)
    assert graph['nodes']['rows']==n and graph['nodes']['columns']==15
    edges=sample['edges'];delta=(xyz[edges[:,0]]-xyz[edges[:,1]])/norm['position_scale']
    attrs=np.concatenate([delta,np.linalg.norm(delta,axis=1,keepdims=True)],axis=1).astype(np.float32)
    np.testing.assert_array_equal(np.array(graph['edge_sets'][0]['features']['values'],dtype=np.float32).reshape(-1,4),attrs)
    arrays=np.load(folder/'predictions.npz',allow_pickle=False);truth=sample['state'].astype(np.float64)
    np.testing.assert_array_equal(arrays['truth'],truth)
    transfers=[];distances=[];phase_means=[]
    for training_case,source_sample in training.items():
        p=source_sample['positions'].astype(np.float64);q=(p-p.mean(axis=0))/norm['position_scale']
        _,ids=cKDTree(q).query(centered,k=1,workers=1)
        transfers.append(source_sample['state'][:,ids,:].astype(np.float64))
        distances.append(float(np.sum((np.ptp(p,axis=0)/norm['position_scale']-extent)**2)))
        phase_means.append(source_sample['state'].astype(np.float64).mean(axis=1))
    closest=int(np.argmin(distances));assert report['closest_extent_training_case']==list(training)[closest]
    baselines={'training_phase_mean':np.broadcast_to(np.mean(phase_means,axis=0)[:,None,:],truth.shape),
               'mean_nearest_transfer':np.mean(transfers,axis=0),'closest_extent_transfer':transfers[closest]}
    for name,expected in baselines.items():
        np.testing.assert_array_equal(arrays[name],expected)
        for key,value in metrics(expected,truth,norm).items():equal(report['baselines'][name][key],value)
    assert arrays['prediction'].shape==truth.shape and np.isfinite(arrays['prediction']).all()
    for key,value in metrics(arrays['prediction'],truth,norm).items():equal(report['model'][key],value)
    passed={key:report['model'][key]<min(r[key] for r in report['baselines'].values()) for key in ['velocity_component_rmse_source_units','pressure_rmse_source_units']}
    assert report['beats_all_baselines']==passed and report['baseline_gate_passed']==all(passed.values())
    for stage in record['trace']:
        assert sha(folder/stage['file'])==stage['sha256'] and (folder/stage['file']).stat().st_size==4*np.prod(stage['shape'])
    return report


def audit(fit,output,evaluation=None):
    manifest=read(Path('scripts/phase-operator-assets.json'));config=read(fit/'training-config.json');selection=read(fit/'selection.json')
    norm=read(fit/'normalization.json');history=read(fit/'progress.json')
    assert sha(Path('scripts/phase-operator-assets.json'))==config['manifest_sha256']
    assert sha(fit/'train_script.py')==config['script_sha256']==sha(Path('scripts/train_phase_operator.py'))
    for name,digest in config['dependencies_sha256'].items():assert sha(Path('scripts')/name)==digest
    for name,key in [('model.json','model_sha256'),('normalization.json','normalization_sha256'),('training-config.json','training_config_sha256'),('validation-reference/evaluation.json','validation_report_sha256')]:assert sha(fit/name)==selection[key]
    roles={x['case']:x['split'] for x in manifest['files']}
    assert roles=={'stable_0':'train','stable_1':'train','stable_3':'train','stable_4':'validation','stable_5':'evaluation'}
    assert config['training_cases']==norm['fit_cases']==['stable_0','stable_1','stable_3']
    assert config['validation_cases']==['stable_4'] and config['evaluation_case']=='stable_5'
    assert not config['evaluation_tensors_loaded'] and not selection['evaluation_tensors_loaded'] and not config['field_inputs']
    samples={x['case']:old_sample(x) for x in manifest['files'] if x['split']!='evaluation'}
    training={k:samples[k] for k in config['training_cases']}
    truth=np.concatenate([s['state'].astype(np.float64) for s in training.values()],axis=1)
    equal(norm['output_mean'],truth.mean(axis=(0,1)));equal(norm['output_std'],truth.std(axis=(0,1)))
    equal(norm['position_scale'],np.mean([np.ptp(s['positions'].astype(np.float64),axis=0).max() for s in training.values()]))
    assert norm['fit_frames']==config['training_frames']==list(range(80))
    best=min(history,key=lambda x:x['validation']['model']['normalized_state_mse'])
    assert best['step']==selection['selected_step'] and best['validation']['model']['normalized_state_mse']==selection['selection_score']
    assert selection['training_updated_weights']==(selection['selected_step']>0)
    expected_steps=[0]+[s for s in range(1,config['settings']['steps']+1) if s%config['settings']['validate_every']==0 or s==config['settings']['steps']]
    assert [x['step'] for x in history]==expected_steps
    validation=reference(fit/'validation-reference','stable_4',samples['stable_4'],training,norm,selection['model_sha256'])
    equal(validation['model']['normalized_state_mse'],selection['selection_score'])
    heldout=None
    if evaluation is not None:
        start=read(evaluation/'evaluation-start.json')
        assert start['selection_sha256']==sha(fit/'selection.json') and start['model_sha256']==selection['model_sha256']
        assert start['tensor_loading_started_unix_ns']>selection['created_unix_ns']
        item=next(x for x in manifest['files'] if x['split']=='evaluation')
        sample=audit_sample(evaluation/'case',item,{'nodes':2048,'neighbors':6})
        heldout=reference(evaluation/'reference','stable_5',sample,training,norm,selection['model_sha256'])
        assert heldout['selection_sha256']==sha(fit/'selection.json') and heldout['selected_step']==selection['selected_step']
        assert heldout['geometry_held_out_from_training_and_selection'] and heldout['same_synthetic_generator']
    report={'passed':True,'scope':'Geometry-only source-ordinal features, training-only scaling/reference baselines and frozen validation selection',
            'case_roles':roles,'selected_step':selection['selected_step'],'selection_sha256':sha(fit/'selection.json'),
            'training_updated_weights':selection['training_updated_weights'],'validation_baseline_gate':validation['baseline_gate_passed'],
            'heldout_evaluated':heldout is not None,'heldout_baseline_gate':None if heldout is None else heldout['baseline_gate_passed'],
            'no_CFD_field_inputs':True,'scientific_acceptance':False,'full_system_complete':False}
    save(output,report);print(json.dumps(report))


def compare(folder,native,output):
    info=read(native/'native.json');norm=read(folder/'normalization.json')
    expected=np.load(folder/'predictions.npz',allow_pickle=False)['prediction'];actual=np.fromfile(native/'frames.f64',dtype='<f8')
    assert info['schema']=='hemo-mgn-source-phase-v1' and info['source_units']=='unverified_publisher_units'
    assert not info['field_inputs'] and not info['physical_time_resolved'] and not info['variable_boundary_conditions_validated']
    assert info['snapshot_indices']==list(range(80)) and info['shape']==list(expected.shape)
    assert actual.size==expected.size and info['maximum_repeat_difference']==0.
    actual=actual.reshape(expected.shape);assert np.isfinite(actual).all()
    error=actual-expected;scaled=error/norm['output_std'];maximum=float(np.abs(scaled).max());rmse=float(np.sqrt(np.mean(scaled**2)))
    assert maximum<=1e-4 and rmse<=2e-5,(maximum,rmse)
    report={'passed':True,'scope':'Native versus PyTorch direct geometry/ordinal fields; not physiological accuracy',
            'native':info,'maximum_difference_over_training_output_std':maximum,'rmse_over_training_output_std':rmse,
            'channel_maximum_absolute_difference_source_units':np.abs(error).max(axis=(0,1)).tolist(),
            'acceptance':{'maximum_scaled_difference':1e-4,'rmse_scaled_difference':2e-5,'exact_repeats':True},
            'native_values_sha256':sha(native/'frames.f64'),'reference_predictions_sha256':sha(folder/'predictions.npz'),
            'scientific_accuracy_evaluation':False,'full_system_complete':False}
    save(output,report);print(json.dumps({'passed':True,'backend':info['backend'],'maximum_scaled_difference':maximum,'rmse_scaled_difference':rmse}))


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    a=sub.add_parser('audit');a.add_argument('fit',type=Path);a.add_argument('output',type=Path);a.add_argument('--evaluation',type=Path)
    c=sub.add_parser('compare');c.add_argument('reference',type=Path);c.add_argument('native',type=Path);c.add_argument('output',type=Path)
    args=parser.parse_args()
    if args.command=='audit':audit(args.fit,args.output,args.evaluation)
    else:compare(args.reference,args.native,args.output)


if __name__=='__main__':main()
