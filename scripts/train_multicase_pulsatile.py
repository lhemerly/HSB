#!/usr/bin/env python3
"""Geometry-separated AneuG training with a frozen selection before evaluation.

All 80 source snapshots are retained; predictions start from snapshots 0 and 1.
Source units, proximity topology and ordinal timing remain research limitations.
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

from fetch_aneug_assets import verify
from meshgraphnet_reference import SCHEMA, evaluate, matrix
from train_pulsatile_meshgraphnet import Model, node_features, edge_features, sha

MANIFEST=Path(__file__).with_name("pulsatile-multicase-assets.json")
SEED=20261026
CHANNELS=["x_velocity","y_velocity","z_velocity","absolute_pressure"]
NORMALIZATION_KEYS=["state_mean","state_std","increment_mean","increment_std","output_mean","output_std","position_center","position_scale"]


def save(path,value):
    with path.open('x') as stream:
        json.dump(value,stream,separators=(',',':'),allow_nan=False);stream.write('\n')


def load_case(item,nodes,neighbors,folder):
    path=Path(item['local_path'])
    verify(path,{"bytes":item['bytes'],"sha256":item['sha256'],"git_blob_sha1":None})
    raw=torch.load(path,map_location='cpu',weights_only=True,mmap=True)
    if type(raw) is not dict:raise ValueError('expected tensor dictionary')
    names=CHANNELS+[a+'_coordinate' for a in 'xyz']
    shapes={tuple(raw[k].shape) for k in names if type(raw[k]) is torch.Tensor}
    if len(shapes)!=1:raise ValueError('inconsistent tensor dimensions')
    shape=next(iter(shapes))
    if len(shape)!=3 or shape[0]!=80 or shape[2]!=1 or not nodes<=shape[1]<=1_000_000:
        raise ValueError('unsupported source dimensions')
    if any(type(raw[k]) is not torch.Tensor or raw[k].dtype!=torch.float32 or not raw[k].is_contiguous() for k in names):
        raise ValueError('expected contiguous float32 source fields')
    seed=int.from_bytes(hashlib.sha256(f'{SEED}:{item["case"]}'.encode()).digest()[:8],'little')
    ids=np.sort(np.random.default_rng(seed).choice(shape[1],nodes,replace=False))
    positions=np.stack([raw[a+'_coordinate'][0,ids,0].numpy() for a in 'xyz'],axis=1)
    state=np.stack([raw[k][:,ids,0].numpy() for k in CHANNELS],axis=2)
    if not np.isfinite(positions).all() or not np.isfinite(state).all():raise ValueError('nonfinite sampled source')
    if len(np.unique(positions,axis=0))!=nodes:raise ValueError('duplicate sampled positions')
    for j,a in enumerate('xyz'):
        if not np.all(raw[a+'_coordinate'][:,ids,0].numpy()==positions[None,:,j]):raise ValueError('point identity changed')
    _,adj=cKDTree(positions.astype(np.float64)).query(positions,k=neighbors+1,workers=1)
    pairs=set()
    for i,row in enumerate(adj):
        for j in row:
            if i!=j:pairs.add((i,int(j)));pairs.add((int(j),i))
    edges=np.array(sorted(pairs),dtype=np.int64)
    folder.mkdir(parents=True,exist_ok=False)
    np.savez_compressed(folder/'sample.npz',positions=positions,state=state,edges=edges,source_point_indices=ids)
    metadata={"case":item['case'],"split":item['split'],"source_sha256":item['sha256'],"source_bytes":item['bytes'],
              "source_node_count":shape[1],"sample_nodes":nodes,"edges":len(edges),"sampling_seed":seed,
              "sample_sha256":sha(folder/'sample.npz'),"source_units":"unverified_publisher_units",
              "topology":"symmetric nearest neighbors on sampled points; not CFD cells", "frames":80}
    save(folder/'sample.json',metadata)
    print(json.dumps({"event":"sampled","case":item['case'],"split":item['split'],"source_nodes":shape[1],"edges":len(edges)}),flush=True)
    return {"item":item,"positions":positions,"state":state,"edges":edges,"folder":folder,"metadata":metadata}


def fit_normalization(cases):
    assert cases and all(c['item']['split']=='train' for c in cases)
    state=np.concatenate([c['state'].astype(np.float64) for c in cases],axis=1)
    increment=state[1:79]-state[:78]
    curvature=state[2:80]-2*state[1:79]+state[:78]
    scale=float(np.mean([np.ptp(c['positions'].astype(np.float64),axis=0).max() for c in cases]))
    norm={"formulation":"second_difference","state_mean":state.mean(axis=(0,1)).tolist(),"state_std":state.std(axis=(0,1)).tolist(),
          "increment_mean":increment.mean(axis=(0,1)).tolist(),"increment_std":increment.std(axis=(0,1)).tolist(),
          "output_mean":curvature.mean(axis=(0,1)).tolist(),"output_std":curvature.std(axis=(0,1)).tolist(),
          "position_center":[0.,0.,0.],"position_scale":scale,
          "geometry_center_policy":"sampled input-coordinate centroid per geometry; no field labels used",
          "fit_cases":[c['item']['case'] for c in cases],"fit_state_frames":list(range(80)),
          "fit_past_increment_end_indices":list(range(1,79)),"fit_output_transition_start_indices":list(range(1,79)),
          "convention":"population_std_f64_fit_then_f32_network"}
    assert scale>0 and all(np.isfinite(norm[k]).all() and np.all(np.array(norm[k])>0) for k in ['state_std','increment_std','output_std'])
    return norm


def bind(case,norm):
    case['norm']=copy.deepcopy(norm)
    case['norm']['position_center']=case['positions'].astype(np.float64).mean(axis=0).tolist()
    case['attributes']=edge_features(case['positions'],case['edges'],case['norm'])
    case['index']=torch.from_numpy(case['edges'])
    case['xyz']=torch.from_numpy(((case['positions'].astype(np.float64)-case['norm']['position_center'])/norm['position_scale']).astype(np.float32))
    case['normalized_state']=torch.from_numpy(((case['state'].astype(np.float64)-norm['state_mean'])/norm['state_std']).astype(np.float32))
    case['constants']={k:torch.tensor(norm[k],dtype=torch.float32) for k in ['state_std','increment_mean','increment_std','output_mean','output_std']}
    return case


def training_features(current,previous,index,case):
    c=case['constants'];angle=2*math.pi*index/80
    ordinal=torch.tensor([index/79,math.sin(angle),math.cos(angle)],dtype=torch.float32).expand(len(current),3)
    increment=((current-previous)*c['state_std']-c['increment_mean'])/c['increment_std']
    return torch.cat([current,case['xyz'],ordinal,increment],dim=1)


def errors(actual,truth,norm):
    diff=actual.astype(np.float64)-truth.astype(np.float64)
    return {"normalized_state_mse":float(np.mean(np.square(diff/np.array(norm['state_std'])))),
            "velocity_vector_relative_l2":float(np.linalg.norm(diff[...,:3])/np.linalg.norm(truth[...,:3])),
            "velocity_component_rmse_source_units":float(np.sqrt(np.mean(diff[...,:3]**2))),
            "pressure_rmse_source_units":float(np.sqrt(np.mean(diff[...,3]**2))),
            "pressure_fluctuation_relative_l2":float(np.linalg.norm(diff[...,3])/np.linalg.norm(truth[...,3]-norm['state_mean'][3]))}


def predict(model,case,keep=False):
    state=case['state'].astype(np.float64);norm=case['norm'];output_std=np.array(norm['output_std']);output_mean=np.array(norm['output_mean'])
    truth=state[2:80];one=[];rollout=[];current=state[1].copy();previous=state[0].copy()
    model.eval()
    with torch.inference_mode():
        for index in range(1,79):
            features=node_features(state[index],case['positions'],index,norm,state[index-1])
            correction=model(features,case['attributes'],case['index']).numpy().astype(np.float64)*output_std+output_mean
            one.append(2*state[index]-state[index-1]+correction)
            if not np.isfinite(one[-1]).all():return {"complete":False,"failure":"nonfinite one-step prediction","completed_steps":len(rollout)},None
            features=node_features(current,case['positions'],index,norm,previous)
            correction=model(features,case['attributes'],case['index']).numpy().astype(np.float64)*output_std+output_mean
            following=2*current-previous+correction
            if not np.isfinite(following).all():return {"complete":False,"failure":"nonfinite rollout","completed_steps":len(rollout)},None
            previous,current=current,following;rollout.append(current.copy())
    one=np.stack(one);rollout=np.stack(rollout)
    metrics={"complete":True,"case":case['item']['case'],"one_step":errors(one,truth,norm),"rollout":errors(rollout,truth,norm),
             "one_step_persistence":errors(state[1:79],truth,norm),
             "one_step_linear_extrapolation":errors(2*state[1:79]-state[:78],truth,norm),
             "rollout_persistence":errors(np.broadcast_to(state[1],truth.shape),truth,norm),
             "rollout_linear_extrapolation":errors(state[1]+np.arange(1,79)[:,None,None]*(state[1]-state[0]),truth,norm)}
    metrics['selection_score']=metrics['one_step']['normalized_state_mse']+metrics['rollout']['normalized_state_mse']
    for horizon in ['one_step','rollout']:
        metrics[horizon+'_beats_both_baselines']={key:metrics[horizon][key]<min(metrics[horizon+'_persistence'][key],metrics[horizon+'_linear_extrapolation'][key]) for key in ['velocity_component_rmse_source_units','pressure_rmse_source_units']}
    metrics['beats_both_baselines_for_both_fields_and_horizons']=all(all(metrics[h+'_beats_both_baselines'].values()) for h in ['one_step','rollout'])
    return metrics,({'truth':truth,'teacher_forced_prediction':one,'rollout_prediction':rollout} if keep else None)


def export_reference(model,case,folder,metrics,arrays):
    folder.mkdir(parents=True,exist_ok=False)
    record=model.export();norm=case['norm'];state=case['state']
    save(folder/'model.json',record);save(folder/'normalization.json',norm);save(folder/'evaluation.json',metrics)
    np.savez_compressed(folder/'predictions.npz',**arrays)
    source_input={"schema":"hemo-mgn-source-ordinal-rollout-v1","source_units":"unverified_publisher_units","formulation":"second_difference",
                  "normalization":{k:norm[k] for k in NORMALIZATION_KEYS},"positions":case['positions'].tolist(),
                  "directed_edges":case['edges'].tolist(),"previous":state[0].tolist(),"current":state[1].tolist(),
                  "initial_snapshot_index":1,"steps":78}
    save(folder/'rollout-input.json',source_input)
    graph={"schema":SCHEMA,"nodes":matrix(node_features(state[1],case['positions'],1,norm,state[0])),
           "edge_sets":[{"name":"proximity","edges":case['edges'].tolist(),"features":matrix(case['attributes'])}]}
    save(folder/'graph.json',graph);stages=[]
    def emit(stage,value):
        name=f'stage-{len(stages):02}.f32';payload=value.numpy().astype('<f4').tobytes();(folder/name).write_bytes(payload)
        stages.append({"stage":stage,"file":name,"shape":list(value.shape),"sha256":hashlib.sha256(payload).hexdigest()})
    evaluate(record,graph,emit)
    with torch.inference_mode():direct=model(node_features(state[1],case['positions'],1,norm,state[0]),case['attributes'],case['index']).numpy()
    np.testing.assert_array_equal(direct,np.fromfile(folder/stages[-1]['file'],dtype='<f4').reshape(direct.shape))
    save(folder/'reference.json',{"schema":SCHEMA,"kind":"geometry_separated_source_ordinal_research",
         "nodes":len(state[0]),"edges":[len(case['edges'])],"case":case['item']['case'],"trace":stages,
         "model_sha256":sha(folder/'model.json'),"evaluation_sha256":sha(folder/'evaluation.json')})


def load_model(record):
    model=Model(record['latent_width'],len(record['processors']),record['node_encoder']['layers'][0]['weight']['rows'])
    pairs=[(model.node_encoder,record['node_encoder']),(model.edge_encoder,record['edge_encoders'][0]),(model.decoder,record['decoder'])]
    for e,n,p in zip(model.edge_updates,model.node_updates,record['processors'],strict=True):pairs.extend([(e,p['edges'][0]),(n,p['nodes'])])
    with torch.no_grad():
        for mlp,r in pairs:
            for layer,data in zip(mlp.layers,r['layers'],strict=True):
                w=data['weight'];layer.weight.copy_(torch.tensor(w['values'],dtype=torch.float32).reshape(w['rows'],w['columns']).T)
                layer.bias.copy_(torch.tensor(data['bias'],dtype=torch.float32))
            if mlp.norm is not None:
                mlp.norm.weight.copy_(torch.tensor(r['normalization']['weight'],dtype=torch.float32));mlp.norm.bias.copy_(torch.tensor(r['normalization']['bias'],dtype=torch.float32))
    assert model.export()==record,'model record round trip changed coefficients'
    return model.eval()


def train(args):
    started=time.monotonic();args.output.mkdir(parents=True,exist_ok=False)
    shutil.copyfile(__file__,args.output/'train_script.py')
    manifest=json.loads(MANIFEST.read_text());items=manifest['files']
    assert {x['case'] for x in items if x['split']=='train'}=={'stable_0','stable_1'}
    assert {x['case'] for x in items if x['split']=='validation'}=={'stable_4'}
    assert {x['case'] for x in items if x['split']=='evaluation'}=={'stable_3'}
    # Evaluation items never reach the tensor loader in this command.
    cases=[load_case(x,args.nodes,args.neighbors,args.output/'cases'/x['case']) for x in items if x['split'] in ('train','validation')]
    training=[c for c in cases if c['item']['split']=='train'];validation=[c for c in cases if c['item']['split']=='validation']
    norm=fit_normalization(training);save(args.output/'normalization.json',norm)
    for case in cases:bind(case,norm)
    model=Model(args.hidden,args.processors,14)
    with torch.no_grad():
        model.decoder.layers[-1].weight.zero_();model.decoder.layers[-1].bias.copy_(torch.tensor(-np.array(norm['output_mean'])/norm['output_std'],dtype=torch.float32))
    optimizer=torch.optim.Adam(model.parameters(),lr=args.learning_rate)
    generator=np.random.default_rng(SEED+2)
    config={"schema":"hemo-geometry-separated-pulsatile-training-v1","manifest_sha256":sha(MANIFEST),"script_sha256":sha(Path(__file__)),
            "dependencies_sha256":{p:sha(Path(__file__).with_name(p)) for p in ['train_pulsatile_meshgraphnet.py','meshgraphnet_reference.py','fetch_aneug_assets.py']},
            "settings":{k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},"seed":SEED,
            "training_cases":[c['item']['case'] for c in training],"validation_cases":[c['item']['case'] for c in validation],
            "evaluation_tensors_loaded":False,"training_transition_starts":list(range(1,79)),
            "sampled_rollout_start_candidates":list(range(1,80-args.horizon)),"channels":CHANNELS,
            "feature_layout":"14: normalized state, centered XYZ, ordinal basis, normalized previous increment",
            "training_objective":"first-step normalized second-difference MSE plus 0.2 times mean normalized-state MSE over the differentiable rollout",
            "selection_objective":"validation one-step plus 78-step rollout normalized-state MSE, includes initialization",
            "source_units":"unverified_publisher_units","physical_time_resolved":False,
            "python":platform.python_version(),"numpy":np.__version__,"scipy":scipy.__version__,"torch":torch.__version__,
            "parameters":sum(p.numel() for p in model.parameters()),"independent_patient_validation":False}
    save(args.output/'training-config.json',config)
    initial,_=predict(model,validation[0]);assert initial['complete']
    best_score=initial['selection_score'];best_step=0;best=copy.deepcopy(model.state_dict())
    history=[{"step":0,"validation":initial,"elapsed_seconds":time.monotonic()-started}]
    print(json.dumps({"event":"baseline","score":best_score,"seconds":history[0]['elapsed_seconds']}),flush=True)
    for step in range(1,args.steps+1):
        model.train();case=training[int(generator.integers(len(training)))];index=int(generator.integers(1,80-args.horizon))
        c=case['constants'];state=case['normalized_state'];current=state[index]+args.noise*torch.randn_like(state[index]);previous=state[index-1]+args.noise*torch.randn_like(state[index-1])
        optimizer.zero_grad(set_to_none=True);losses=[];first_loss=None
        for offset in range(args.horizon):
            prediction=model(training_features(current,previous,index+offset,case),case['attributes'],case['index'])
            following=2*current-previous+(prediction*c['output_std']+c['output_mean'])/c['state_std']
            expected=state[index+offset+1]
            if offset==0:
                target=((expected-2*current+previous)*c['state_std']-c['output_mean'])/c['output_std']
                first_loss=torch.nn.functional.mse_loss(prediction,target)
            losses.append(torch.nn.functional.mse_loss(following,expected));previous,current=current,following
        loss=first_loss+0.2*torch.stack(losses).mean()
        if not torch.isfinite(loss):raise FloatingPointError('nonfinite training objective')
        loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True);optimizer.step()
        rate=args.learning_rate*(0.1+0.9*0.5*(1+math.cos(math.pi*step/args.steps)))
        for group in optimizer.param_groups:group['lr']=rate
        if step%args.validate_every==0 or step==args.steps:
            metrics,_=predict(model,validation[0]);row={"step":step,"training_case":case['item']['case'],"start":index,"loss":loss.item(),"learning_rate":rate,"validation":metrics,"elapsed_seconds":time.monotonic()-started};history.append(row)
            if metrics['complete'] and metrics['selection_score']<best_score:
                best_score=metrics['selection_score'];best_step=step;best=copy.deepcopy(model.state_dict())
            (args.output/'progress.json').write_text(json.dumps(history,indent=2,allow_nan=False)+'\n')
            print(json.dumps({"step":step,"loss":loss.item(),"validation_score":metrics.get('selection_score'),"best_step":best_step,"seconds":row['elapsed_seconds']}),flush=True)
    model.load_state_dict(best);record=model.export();save(args.output/'model.json',record)
    metrics,arrays=predict(model,validation[0],True)
    export_reference(model,validation[0],args.output/'validation-reference',metrics,arrays)
    frozen={"schema":"hemo-pulsatile-frozen-selection-v1","selected_step":best_step,"selection_score":best_score,
            "model_sha256":sha(args.output/'model.json'),"normalization_sha256":sha(args.output/'normalization.json'),
            "training_config_sha256":sha(args.output/'training-config.json'),"validation_report_sha256":sha(args.output/'validation-reference/evaluation.json'),
            "evaluation_tensors_loaded":False,"training_updated_weights":best_step>0,"created_unix_ns":time.time_ns(),
            "scientific_acceptance":False,"full_system_complete":False}
    save(args.output/'selection.json',frozen)
    print(json.dumps({"event":"selection_frozen",**frozen,"wall_seconds":time.monotonic()-started}),flush=True)


def heldout(args):
    started=time.monotonic();selection=json.loads((args.fit/'selection.json').read_text())
    config=json.loads((args.fit/'training-config.json').read_text());manifest=json.loads(MANIFEST.read_text())
    assert not selection['evaluation_tensors_loaded'] and not config['evaluation_tensors_loaded']
    assert sha(MANIFEST)==config['manifest_sha256']
    assert sha(Path(__file__))==config['script_sha256']==sha(args.fit/'train_script.py')
    for name,digest in config['dependencies_sha256'].items():assert sha(Path(__file__).with_name(name))==digest
    for name,key in [('model.json','model_sha256'),('normalization.json','normalization_sha256'),('training-config.json','training_config_sha256'),('validation-reference/evaluation.json','validation_report_sha256')]:
        assert sha(args.fit/name)==selection[key]
    args.output.mkdir(parents=True,exist_ok=False)
    save(args.output/'evaluation-start.json',{"selection_sha256":sha(args.fit/'selection.json'),"model_sha256":selection['model_sha256'],"tensor_loading_started_unix_ns":time.time_ns(),"selected_step":selection['selected_step']})
    model=load_model(json.loads((args.fit/'model.json').read_text()))
    item=next(x for x in manifest['files'] if x['split']=='evaluation')
    assert item['case'] not in config['training_cases']+config['validation_cases']
    case=load_case(item,config['settings']['nodes'],config['settings']['neighbors'],args.output/'case')
    bind(case,json.loads((args.fit/'normalization.json').read_text()))
    metrics,arrays=predict(model,case,True)
    metrics.update({"selection_sha256":sha(args.fit/'selection.json'),"selected_step":selection['selected_step'],"geometry_held_out_from_training_and_selection":True,
                    "same_synthetic_generator":True,"independent_patient_validation":False,"physical_time_resolved":False,"si_mapping_verified":False,
                    "full_system_complete":False,"wall_seconds":time.monotonic()-started})
    if metrics['complete']:export_reference(model,case,args.output/'reference',metrics,arrays)
    else:save(args.output/'failed-evaluation.json',metrics)
    print(json.dumps({"event":"heldout_evaluated","metrics":metrics}),flush=True)


def main():
    parser=argparse.ArgumentParser(description=__doc__);sub=parser.add_subparsers(dest='command',required=True)
    t=sub.add_parser('train');t.add_argument('--output',type=Path,required=True)
    t.add_argument('--nodes',type=int,default=2048);t.add_argument('--neighbors',type=int,default=6)
    t.add_argument('--hidden',type=int,default=32);t.add_argument('--processors',type=int,default=3)
    t.add_argument('--steps',type=int,default=6000);t.add_argument('--validate-every',type=int,default=500)
    t.add_argument('--horizon',type=int,default=3);t.add_argument('--learning-rate',type=float,default=0.001);t.add_argument('--noise',type=float,default=0.0005)
    e=sub.add_parser('evaluate');e.add_argument('--fit',type=Path,required=True);e.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();torch.set_num_threads(4);torch.manual_seed(SEED);torch.use_deterministic_algorithms(True)
    if args.command=='train':
        if not (128<=args.nodes<=8192 and 1<=args.neighbors<=16 and 8<=args.hidden<=64 and 1<=args.processors<=8 and 1<=args.steps<=20000 and 1<=args.validate_every<=args.steps and 1<=args.horizon<=8 and 0<args.learning_rate<=0.01 and 0<=args.noise<=0.01):parser.error('training resource limits')
        train(args)
    else:heldout(args)


if __name__=='__main__':main()
