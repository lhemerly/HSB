#!/usr/bin/env python3
"""Direct geometry/ordinal-index research operator, with no CFD field inputs.

The source has fixed boundary conditions and unresolved physical units/timestamps.
This experiment does not establish arbitrary boundary conditioning or physiology.
"""
import argparse
import copy
import hashlib
import json
import math
from pathlib import Path
import platform
import shutil
import time

import numpy as np
import scipy
from scipy.spatial import cKDTree
import torch

from meshgraphnet_reference import SCHEMA, evaluate, matrix
from train_pulsatile_meshgraphnet import Model, edge_features, sha
from train_multicase_pulsatile import load_case, load_model

MANIFEST=Path(__file__).with_name('phase-operator-assets.json')
SEED=20261026
DEPENDENCIES=['train_multicase_pulsatile.py','train_pulsatile_meshgraphnet.py','meshgraphnet_reference.py','fetch_aneug_assets.py']


def save(path,value):
    with path.open('x') as stream:json.dump(value,stream,separators=(',',':'),allow_nan=False);stream.write('\n')


def old_sample(item):
    for path_key,sha_key in [('sample_path','sample_sha256'),('sample_metadata_path','sample_metadata_sha256')]:
        assert sha(Path(item[path_key]))==item[sha_key]
    meta=json.loads(Path(item['sample_metadata_path']).read_text())
    assert meta['case']==item['case'] and meta['source_sha256']==item['sha256']
    with np.load(item['sample_path'],allow_pickle=False) as arrays:
        sample={key:arrays[key] for key in arrays.files}
    assert sample['state'].shape==(80,2048,4) and sample['positions'].shape==(2048,3)
    assert np.isfinite(sample['state']).all() and np.isfinite(sample['positions']).all()
    return {'item':item,**sample}


def normalizer(training):
    assert all(c['item']['split']=='train' for c in training)
    state=np.concatenate([c['state'].astype(np.float64) for c in training],axis=1)
    scale=float(np.mean([np.ptp(c['positions'].astype(np.float64),axis=0).max() for c in training]))
    norm={'output_mean':state.mean(axis=(0,1)).tolist(),'output_std':state.std(axis=(0,1)).tolist(),
          'position_scale':scale,'fit_cases':[c['item']['case'] for c in training],
          'fit_frames':list(range(80)),'source_units':'unverified_publisher_units',
          'position_center_policy':'per-input-geometry centroid; no field labels',
          'position_extent_policy':'per-input-geometry axis extents divided by common training position scale'}
    assert scale>0 and np.isfinite(scale) and np.isfinite(norm['output_mean']).all()
    assert np.isfinite(norm['output_std']).all() and np.all(np.array(norm['output_std'])>0)
    return norm


def geometry(sample,norm):
    # Only geometry reaches the prediction path. State/field labels are omitted.
    xyz=sample['positions'].astype(np.float64)
    centered=(xyz-xyz.mean(axis=0))/norm['position_scale'];extent=np.ptp(xyz,axis=0)/norm['position_scale']
    static=np.concatenate([centered,np.broadcast_to(extent,centered.shape)],axis=1).astype(np.float32)
    return {'positions':sample['positions'],'edges':sample['edges'],
            'attributes':edge_features(sample['positions'],sample['edges'],norm),
            'index':torch.from_numpy(sample['edges']),'static':torch.from_numpy(static),
            'centered':centered,'extent':extent}


def features(graph,index):
    temporal=[index/79]
    for frequency in range(1,5):
        angle=2*math.pi*frequency*index/80;temporal.extend([math.sin(angle),math.cos(angle)])
    return torch.cat([graph['static'],torch.tensor(temporal,dtype=torch.float32).expand(len(graph['positions']),9)],dim=1)


def predict(model,graph,norm):
    model.eval();frames=[]
    with torch.inference_mode():
        for index in range(80):
            value=model(features(graph,index),graph['attributes'],graph['index']).numpy().astype(np.float64)
            frames.append(value*norm['output_std']+norm['output_mean'])
    result=np.stack(frames)
    if not np.isfinite(result).all():raise FloatingPointError('nonfinite direct field prediction')
    return result


def metrics(prediction,truth,norm):
    truth=truth.astype(np.float64)
    error=prediction.astype(np.float64)-truth
    return {'normalized_state_mse':float(np.mean((error/norm['output_std'])**2)),
            'velocity_vector_relative_l2':float(np.linalg.norm(error[...,:3])/np.linalg.norm(truth[...,:3])),
            'velocity_component_rmse_source_units':float(np.sqrt(np.mean(error[...,:3]**2))),
            'pressure_rmse_source_units':float(np.sqrt(np.mean(error[...,3]**2))),
            'pressure_fluctuation_relative_l2':float(np.linalg.norm(error[...,3])/np.linalg.norm(truth[...,3]-norm['output_mean'][3]))}


def baselines(training,graph,norm):
    transferred=[];shape_distances=[]
    for case in training:
        source=case['geometry'];_,nearest=cKDTree(source['centered']).query(graph['centered'],k=1,workers=1)
        transferred.append(case['state'][:,nearest,:].astype(np.float64))
        shape_distances.append(float(np.sum((source['extent']-graph['extent'])**2)))
    closest=int(np.argmin(shape_distances))
    means=np.stack([case['state'].astype(np.float64).mean(axis=1) for case in training]).mean(axis=0)
    return {'training_phase_mean':np.broadcast_to(means[:,None,:],transferred[0].shape).copy(),
            'mean_nearest_transfer':np.mean(transferred,axis=0),
            'closest_extent_transfer':transferred[closest]},training[closest]['item']['case']


def assess(prediction,case,norm,baseline,closest):
    result={'case':case['item']['case'],'model':metrics(prediction,case['state'],norm),
            'baselines':{name:metrics(value,case['state'],norm) for name,value in baseline.items()},
            'closest_extent_training_case':closest,'frames':80,'field_inputs':False,'true_initial_fields_required':False,
            'source_units':'unverified_publisher_units','physical_time_resolved':False,'variable_boundary_conditions_validated':False,
            'independent_patient_validation':False,'scientific_acceptance':False,'full_system_complete':False}
    result['beats_all_baselines']={key:result['model'][key]<min(r[key] for r in result['baselines'].values()) for key in ['velocity_component_rmse_source_units','pressure_rmse_source_units']}
    result['baseline_gate_passed']=all(result['beats_all_baselines'].values())
    return result


def export(model,case,norm,prediction,baseline,report,folder):
    folder.mkdir(parents=True,exist_ok=False);graph=case['geometry'];record=model.export()
    save(folder/'model.json',record);save(folder/'normalization.json',norm);save(folder/'evaluation.json',report)
    np.savez_compressed(folder/'predictions.npz',prediction=prediction,truth=case['state'].astype(np.float64),**baseline)
    source={'schema':'hemo-mgn-source-phase-v1','source_units':'unverified_publisher_units',
            'normalization':{k:norm[k] for k in ['output_mean','output_std','position_scale']},
            'positions':graph['positions'].tolist(),'directed_edges':graph['edges'].tolist(),'snapshot_indices':list(range(80))}
    save(folder/'phase-input.json',source)
    graph_record={'schema':SCHEMA,'nodes':matrix(features(graph,10)),
                  'edge_sets':[{'name':'proximity','edges':graph['edges'].tolist(),'features':matrix(graph['attributes'])}]}
    save(folder/'graph.json',graph_record);stages=[]
    def emit(stage,value):
        name=f'stage-{len(stages):02}.f32';payload=value.numpy().astype('<f4').tobytes();(folder/name).write_bytes(payload)
        stages.append({'stage':stage,'file':name,'shape':list(value.shape),'sha256':hashlib.sha256(payload).hexdigest()})
    evaluate(record,graph_record,emit)
    with torch.inference_mode():direct=model(features(graph,10),graph['attributes'],graph['index']).numpy()
    np.testing.assert_array_equal(direct,np.fromfile(folder/stages[-1]['file'],dtype='<f4').reshape(direct.shape))
    save(folder/'reference.json',{'schema':SCHEMA,'kind':'direct_geometry_source_ordinal_operator_research',
         'nodes':len(graph['positions']),'edges':[len(graph['edges'])],'case':case['item']['case'],'snapshot_index':10,
         'trace':stages,'model_sha256':sha(folder/'model.json'),'evaluation_sha256':sha(folder/'evaluation.json')})


def train(args):
    started=time.monotonic();args.output.mkdir(parents=True,exist_ok=False);shutil.copyfile(__file__,args.output/'train_script.py')
    manifest=json.loads(MANIFEST.read_text());items=manifest['files']
    assert [x['case'] for x in items if x['split']=='train']==['stable_0','stable_1','stable_3']
    assert [x['case'] for x in items if x['split']=='validation']==['stable_4']
    assert [x['case'] for x in items if x['split']=='evaluation']==['stable_5']
    cases=[old_sample(x) for x in items if x['split']!='evaluation']
    training=[c for c in cases if c['item']['split']=='train'];validation=next(c for c in cases if c['item']['split']=='validation')
    norm=normalizer(training);save(args.output/'normalization.json',norm)
    for case in cases:
        case['geometry']=geometry(case,norm)
        case['targets']=torch.from_numpy(((case['state'].astype(np.float64)-norm['output_mean'])/norm['output_std']).astype(np.float32))
    baseline,closest=baselines(training,validation['geometry'],norm)
    model=Model(args.hidden,args.processors,15)
    with torch.no_grad():model.decoder.layers[-1].weight.zero_();model.decoder.layers[-1].bias.zero_()
    optimizer=torch.optim.Adam(model.parameters(),lr=args.learning_rate);generator=np.random.default_rng(SEED+3)
    config={'schema':'hemo-direct-phase-training-v1','manifest_sha256':sha(MANIFEST),'script_sha256':sha(Path(__file__)),
            'dependencies_sha256':{name:sha(Path(__file__).with_name(name)) for name in DEPENDENCIES},
            'settings':{k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},'seed':SEED,
            'training_cases':[c['item']['case'] for c in training],'validation_cases':['stable_4'],'evaluation_case':'stable_5',
            'evaluation_tensors_loaded':False,'training_frames':list(range(80)),
            'features':'15: centered XYZ/common training scale; three input geometry extents/common scale; index/79; sin/cos of harmonics 1..4 with ordinal period 80',
            'selection_objective':'validation normalized field MSE over all 80 independently predicted frames, includes initialized global training-mean baseline',
            'field_inputs':False,'physical_time_resolved':False,'variable_boundary_conditions_validated':False,'metric_arithmetic':'float64',
            'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'torch':torch.__version__,
            'parameters':sum(p.numel() for p in model.parameters()),'scientific_acceptance':False}
    save(args.output/'training-config.json',config)
    initial=assess(predict(model,validation['geometry'],norm),validation,norm,baseline,closest)
    history=[{'step':0,'validation':initial,'elapsed_seconds':time.monotonic()-started}]
    best_score=initial['model']['normalized_state_mse'];best_step=0;best=copy.deepcopy(model.state_dict())
    print(json.dumps({'event':'initialized','validation_score':best_score,'parameters':config['parameters']}),flush=True)
    for step in range(1,args.steps+1):
        model.train();case=training[int(generator.integers(len(training)))];index=int(generator.integers(80));graph=case['geometry']
        optimizer.zero_grad(set_to_none=True);prediction=model(features(graph,index),graph['attributes'],graph['index'])
        loss=torch.nn.functional.mse_loss(prediction,case['targets'][index])
        if not torch.isfinite(loss):raise FloatingPointError('nonfinite training loss')
        loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True);optimizer.step()
        rate=args.learning_rate*(0.1+0.9*0.5*(1+math.cos(math.pi*step/args.steps)))
        for group in optimizer.param_groups:group['lr']=rate
        if step%args.validate_every==0 or step==args.steps:
            report=assess(predict(model,validation['geometry'],norm),validation,norm,baseline,closest)
            row={'step':step,'case':case['item']['case'],'index':index,'loss':loss.item(),'learning_rate':rate,'validation':report,'elapsed_seconds':time.monotonic()-started};history.append(row)
            score=report['model']['normalized_state_mse']
            if score<best_score:best_score=score;best_step=step;best=copy.deepcopy(model.state_dict())
            (args.output/'progress.json').write_text(json.dumps(history,indent=2,allow_nan=False)+'\n')
            print(json.dumps({'step':step,'loss':loss.item(),'validation_score':score,'best_step':best_step,'seconds':row['elapsed_seconds']}),flush=True)
    model.load_state_dict(best);save(args.output/'model.json',model.export())
    prediction=predict(model,validation['geometry'],norm);report=assess(prediction,validation,norm,baseline,closest)
    export(model,validation,norm,prediction,baseline,report,args.output/'validation-reference')
    selection={'schema':'hemo-direct-phase-frozen-selection-v1','selected_step':best_step,'selection_score':best_score,
         'model_sha256':sha(args.output/'model.json'),'normalization_sha256':sha(args.output/'normalization.json'),
         'training_config_sha256':sha(args.output/'training-config.json'),'validation_report_sha256':sha(args.output/'validation-reference/evaluation.json'),
         'evaluation_tensors_loaded':False,'training_updated_weights':best_step>0,'created_unix_ns':time.time_ns(),
         'scientific_acceptance':False,'full_system_complete':False}
    save(args.output/'selection.json',selection)
    print(json.dumps({'event':'selection_frozen',**selection,'wall_seconds':time.monotonic()-started}),flush=True)


def heldout(args):
    started=time.monotonic();config=json.loads((args.fit/'training-config.json').read_text());selection=json.loads((args.fit/'selection.json').read_text())
    assert not config['evaluation_tensors_loaded'] and not selection['evaluation_tensors_loaded']
    assert sha(MANIFEST)==config['manifest_sha256'] and sha(Path(__file__))==config['script_sha256']==sha(args.fit/'train_script.py')
    for name,digest in config['dependencies_sha256'].items():assert sha(Path(__file__).with_name(name))==digest
    for name,key in [('model.json','model_sha256'),('normalization.json','normalization_sha256'),('training-config.json','training_config_sha256'),('validation-reference/evaluation.json','validation_report_sha256')]:assert sha(args.fit/name)==selection[key]
    args.output.mkdir(parents=True,exist_ok=False)
    save(args.output/'evaluation-start.json',{'selection_sha256':sha(args.fit/'selection.json'),'model_sha256':selection['model_sha256'],'tensor_loading_started_unix_ns':time.time_ns()})
    manifest=json.loads(MANIFEST.read_text());item=next(x for x in manifest['files'] if x['split']=='evaluation')
    assert item['case']==config['evaluation_case'] and item['case'] not in config['training_cases']+config['validation_cases']
    case=load_case(item,2048,6,args.output/'case');norm=json.loads((args.fit/'normalization.json').read_text());case['geometry']=geometry(case,norm)
    training=[old_sample(x) for x in manifest['files'] if x['split']=='train']
    for old in training:old['geometry']=geometry(old,norm)
    baseline,closest=baselines(training,case['geometry'],norm);model=load_model(json.loads((args.fit/'model.json').read_text()))
    prediction=predict(model,case['geometry'],norm);report=assess(prediction,case,norm,baseline,closest)
    report.update({'selection_sha256':sha(args.fit/'selection.json'),'selected_step':selection['selected_step'],
                   'geometry_held_out_from_training_and_selection':True,'same_synthetic_generator':True,'wall_seconds':time.monotonic()-started})
    export(model,case,norm,prediction,baseline,report,args.output/'reference')
    print(json.dumps({'event':'heldout_evaluated','metrics':report}),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    t=sub.add_parser('train');t.add_argument('--output',type=Path,required=True);t.add_argument('--hidden',type=int,default=64)
    t.add_argument('--processors',type=int,default=4);t.add_argument('--steps',type=int,default=6000)
    t.add_argument('--validate-every',type=int,default=500);t.add_argument('--learning-rate',type=float,default=0.001)
    e=sub.add_parser('evaluate');e.add_argument('--fit',type=Path,required=True);e.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();torch.set_num_threads(4);torch.manual_seed(SEED);torch.use_deterministic_algorithms(True)
    if args.command=='train':
        if not(8<=args.hidden<=64 and 1<=args.processors<=8 and 1<=args.steps<=20000 and 1<=args.validate_every<=args.steps and 0<args.learning_rate<=0.01):parser.error('training resource limits')
        train(args)
    else:heldout(args)


if __name__=='__main__':main()
