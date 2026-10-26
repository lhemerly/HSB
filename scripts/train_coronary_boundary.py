#!/usr/bin/env python3
"""Fit conditional interior pressure/velocity from geometry and boundary history.

Patient-derived public CFD references; declared CGS conversions are unverified.
No true interior/initial state, outlet flow, inlet pressure or phase index enters
features. Supplied boundary traces are conditions, not predicted circulation.
"""
import argparse
import copy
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
from prepare_coronary_reference import sha
from train_pulsatile_meshgraphnet import Model as BaseModel, Mlp, edge_features
from meshgraphnet_reference import SCHEMA, evaluate, matrix
import coronary_region_objective as regional
import coronary_context_graph as context_graph

MANIFEST=Path(__file__).with_name('coronary-boundary-assets.json')
SEED=20261026
DEPENDENCIES=['train_pulsatile_meshgraphnet.py','meshgraphnet_reference.py','prepare_coronary_boundary.py','prepare_coronary_reference.py','prepare_coronary_directions.py','run_coronary_native.py','prepare_coronary_port_features.py','coronary_region_objective.py','prepare_coronary_regions.py','coronary_context_graph.py']


class Model(BaseModel):
    def __init__(self, hidden, processors, input_width, edge_width=4):
        super().__init__(hidden, processors, input_width)
        if edge_width != 4:
            assert edge_width == 8
            self.edge_encoder = Mlp(edge_width, hidden, hidden)

    def export(self):
        result = super().export()
        result['edge_names'] = ['mesh_and_boundary']
        return result


def load_model_record(record):
    assert record['edge_names'] == ['mesh_and_boundary'] and len(record['edge_encoders']) == 1
    model = Model(record['latent_width'], len(record['processors']),
                  record['node_encoder']['layers'][0]['weight']['rows'],
                  record['edge_encoders'][0]['layers'][0]['weight']['rows'])
    pairs = [(model.node_encoder, record['node_encoder']), (model.edge_encoder, record['edge_encoders'][0]),
             (model.decoder, record['decoder'])]
    for e, n, p in zip(model.edge_updates, model.node_updates, record['processors'], strict=True):
        assert len(p['edges']) == 1
        pairs.extend([(e, p['edges'][0]), (n, p['nodes'])])
    with torch.no_grad():
        for mlp, value in pairs:
            for layer, data in zip(mlp.layers, value['layers'], strict=True):
                w = data['weight']
                layer.weight.copy_(torch.tensor(w['values'], dtype=torch.float32).reshape(w['rows'], w['columns']).T)
                layer.bias.copy_(torch.tensor(data['bias'], dtype=torch.float32))
            if mlp.norm is not None:
                mlp.norm.weight.copy_(torch.tensor(value['normalization']['weight'], dtype=torch.float32))
                mlp.norm.bias.copy_(torch.tensor(value['normalization']['bias'], dtype=torch.float32))
    assert model.export() == record, 'model record round trip changed coefficients'
    return model.eval()


def save(path,value):
    with path.open('x') as f:json.dump(value,f,separators=(',',':'),allow_nan=False);f.write('\n')


def load_case(item,root):
    assert item['split'] in ['train','validation']
    directory=root/'prepared'/item['case'];report=json.loads((directory/'preparation.json').read_text())
    assert report['manifest_sha256']==sha(MANIFEST) and report['case']==item['case'] and report['split']==item['split']
    assert report['script_sha256']==sha(root/'prepare_script.py')
    assert report['decoder_sha256']==sha(Path(__file__).with_name('prepare_coronary_reference.py'))
    for name in ['geometry.npz','conditions.npz','targets.npz']:
        assert sha(directory/name)==report['output_sha256'][name]
    with np.load(directory/'geometry.npz',allow_pickle=False) as a:g={k:a[k] for k in a.files}
    with np.load(directory/'conditions.npz',allow_pickle=False) as a:c={k:a[k] for k in a.files}
    with np.load(directory/'targets.npz',allow_pickle=False) as a:truth=a['fields_source'].astype(np.float64)*[.01,.01,.01,.1]
    inlet=int(np.flatnonzero(g['port_is_inlet'])[0]);outlets=np.flatnonzero(~g['port_is_inlet'])
    area=g['port_area_source_squared']*.01**2;position=g['positions_source']*.01
    pressure=c['outlet_pressure_source']*.1;flow=c['inlet_outward_flow_source']*.01**3
    speed=-flow/area[inlet]
    p_ref=np.average(pressure,axis=1,weights=area[outlets])
    distance=g['port_distance_source'][:,outlets]*.01
    assert np.all(distance>0)
    weights=(distance.min(axis=1,keepdims=True)/distance)**2
    weights/=weights.sum(axis=1,keepdims=True)
    baseline=pressure@weights.T
    volume_weights=g['nodal_volume_source_cubed']/g['nodal_volume_source_cubed'].sum()
    return {'case':item['case'],'split':item['split'],'geometry':g,'conditions':c,'truth':truth,
            'positions':position,'inlet':inlet,'outlets':outlets,'area':area,'outlet_pressure':pressure,
            'speed':speed,'p_ref':p_ref,'p_base':baseline,'weights':volume_weights,'frames':list(range(2,len(truth))),
            'source_sha256':{name:sha(directory/name) for name in ['geometry.npz','conditions.npz','targets.npz','preparation.json']}}


def normalizer(training):
    assert all(c['split']=='train' for c in training)
    vs=[];ps=[]
    for c in training:
        selected=c['frames'];v=c['truth'][selected,:,:3];residual=c['truth'][selected,:,3]-c['p_base'][selected]
        vs.append(float(np.mean(np.einsum('tnc,n->tc',v*v,c['weights']))))
        ps.append(float(np.mean(np.einsum('tn,n->t',residual*residual,c['weights']))))
    result={'position_scale':float(np.mean([np.ptp(c['positions'],axis=0).max() for c in training])),
            'velocity_scale':float(np.sqrt(np.mean(vs))),'pressure_scale':float(np.sqrt(np.mean(ps))),
            'source_dt_scale':float(np.mean([c['geometry']['source_step_interval'] for c in training])),
            'pressure_gauge_mode':'time_dependent_offset_invariant',
            'fit_cases':[c['case'] for c in training],'fit_frames':{c['case']:c['frames'] for c in training},
            'declared_scales':{'metres_per_source_unit':.01,'velocity_to_m_s':.01,'pressure_to_pa':.1,'flow_to_m3_s':.01**3},
            'physical_units_verified':False,'timestamps_verified':False}
    assert all(np.isfinite(result[k]) and result[k]>0 for k in ['position_scale','velocity_scale','pressure_scale','source_dt_scale'])
    return result


def geometric_frame(case,root,frame,use_directions,port_features=None):
    g=case['geometry'];basis=np.eye(3)
    if frame=='inlet_outlet':
        axial=-g['port_normals'][case['inlet']];axial=axial/np.linalg.norm(axial)
        displacement=g['port_centroids_source'][case['outlets']]-g['port_centroids_source'][case['inlet']]
        transverse=displacement-(displacement@axial)[:,None]*axial
        scores=np.linalg.norm(transverse,axis=1)*case['area'][case['outlets']]
        selected=transverse[int(np.argmax(scores))];assert np.linalg.norm(selected)>1e-10
        secondary=selected/np.linalg.norm(selected);basis=np.column_stack([axial,secondary,np.cross(axial,secondary)])
        np.testing.assert_allclose(basis.T@basis,np.eye(3),rtol=0,atol=1e-12);assert np.linalg.det(basis)>0
    case['source_truth']=case['truth'].copy();case['basis']=basis;case['frame']=frame
    case['positions']=case['positions']@basis
    case['truth']=case['truth'].copy();case['truth'][:,:,:3]=case['truth'][:,:,:3]@basis
    g['port_centroids_source']=g['port_centroids_source']@basis;g['port_normals']=g['port_normals']@basis
    if use_directions:
        path=root/'directions'/(case['case']+'.npz');record=json.loads(path.with_suffix('.json').read_text())
        assert record['geometry_only'] and sha(path)==record['output_sha256'] and record['script_sha256']==sha(Path(__file__).with_name('prepare_coronary_directions.py'))
        for p,digest in record['input_sha256'].items():assert sha(p)==digest
        with np.load(path,allow_pickle=False) as values:
            case['directions']=np.concatenate([values['inlet_distance_gradient_direction']@basis,values['nearest_wall_direction']@basis],axis=1)
        case['source_sha256']['directions.npz']=sha(path)
    if port_features is not None:
        path=port_features/(case['case']+'.npz');record=json.loads(path.with_suffix('.json').read_text())
        assert record['geometry_only'] and not record['target_arrays_loaded'] and not record['boundary_traces_loaded']
        assert sha(path)==record['output_sha256'] and record['script_sha256']==sha(Path(__file__).with_name('prepare_coronary_port_features.py'))
        for p,digest in record['input_sha256'].items():assert sha(p)==digest
        report=json.loads((root/'prepared'/case['case']/'preparation.json').read_text())
        with np.load(path,allow_pickle=False) as values:
            np.testing.assert_array_equal(values['port_labels'],[p['label'] for p in report['ports']])
            np.testing.assert_array_equal(values['volume_node_ids'],g['volume_node_ids'])
            np.testing.assert_array_equal(values['port_distance_source'],g['port_distance_source'])
            directions=values['port_distance_gradient_direction']
        assert directions.shape==(len(case['positions']),len(case['area']),3) and np.isfinite(directions).all()
        np.testing.assert_allclose(np.linalg.norm(directions,axis=2),1,rtol=0,atol=1e-12)
        case['port_directions']=directions@basis
        case['source_sha256']['port_features.npz']=sha(path)
        case['source_sha256']['port_features.json']=sha(path.with_suffix('.json'))


def graph(case,norm):
    g=case['geometry'];n=len(case['positions']);p=g['port_centroids_source']*.01;ports=len(p)
    positions=np.concatenate([case['positions'],p]);center=positions.mean(axis=0);extent=np.ptp(positions,axis=0)
    static=np.zeros((n+ports,15));static[:,:3]=(positions-center)/norm['position_scale'];static[:,3:6]=extent/norm['position_scale']
    static[:n,6]=g['wall_distance_source']*.01/norm['position_scale']
    static[:n,7]=g['port_distance_source'][:,case['inlet']]*.01/norm['position_scale']
    static[n:,7]=np.linalg.norm(p-p[case['inlet']],axis=1)/norm['position_scale']
    static[:n,8]=1;static[n+case['inlet'],9]=1;static[n+case['outlets'],10]=1
    static[n:,11:14]=g['port_normals'];static[n:,14]=case['area']/norm['position_scale']**2
    if 'directions' in case:
        extra=np.zeros((n+ports,6));extra[:n]=case['directions'];static=np.concatenate([static,extra],axis=1)
    # Optional bounded return messages summarize geometry/boundary latent states.
    # Interior labels never enter node features or graph construction.
    context=context_graph.edges(g['port_distance_source'],norm)
    edges=np.concatenate([g['mesh_edges'],context]).astype(np.int64)
    edges=edges[np.lexsort((edges[:,1],edges[:,0]))]
    assert len(np.unique(edges,axis=0))==len(edges)
    assert np.bincount(edges[:,1],minlength=n+ports).max()<=1024
    attributes=edge_features(positions,edges,norm)
    if 'port_directions' in case:
        extra=context_graph.descriptors(edges,n,g['port_distance_source'],case['port_directions'],norm['position_scale'])
        attributes=torch.cat([attributes,torch.from_numpy(extra)],dim=1)
    return {'n':n,'ports':ports,'positions':positions,'static':static.astype(np.float32),'edges':edges,
            'index':torch.from_numpy(edges),'attributes':attributes}


def features(case,graph,index,norm):
    assert index in case['frames']
    # Rigid incompressible momentum depends on the spatial pressure gradient.
    # A common outlet pressure offset C(t) must not change predicted velocity or
    # pressure residuals. Missing mode is only for exact replay of frozen fits.
    mode=norm.get('pressure_gauge_mode','legacy_reference_differences')
    assert mode in ['time_dependent_offset_invariant','legacy_reference_differences']
    legacy=mode=='legacy_reference_differences'
    dynamic=np.zeros((graph['n']+graph['ports'],9 if legacy else 7),dtype=np.float64)
    for lag in range(3):
        dynamic[:,lag]=case['speed'][index-lag]/norm['velocity_scale']
        dynamic[graph['n']+case['outlets'],3+lag]=(case['outlet_pressure'][index-lag]-case['p_ref'][index-lag])/norm['pressure_scale']
    if legacy:
        dynamic[:,6]=(case['p_ref'][index]-case['p_ref'][index-1])/norm['pressure_scale']
        dynamic[:,7]=(case['p_ref'][index-1]-case['p_ref'][index-2])/norm['pressure_scale']
    dynamic[:,-1]=case['geometry']['source_step_interval']/norm['source_dt_scale']
    return torch.from_numpy(np.concatenate([graph['static'],dynamic.astype(np.float32)],axis=1))


def predict(model,case,norm):
    model.eval();outputs=[];g=case['graph']
    with torch.inference_mode():
        for i in case['frames']:
            raw=model(features(case,g,i,norm),g['attributes'],g['index'])[:g['n']].numpy().astype(np.float64)
            result=raw*np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
            result[:,3]+=case['p_base'][i];outputs.append(result)
    value=np.stack(outputs);assert np.isfinite(value).all();return value


def metrics(prediction,case,norm):
    indices=case['frames'];truth=case['truth'][indices];error=prediction-truth;w=case['weights']
    v_sq=np.mean(np.einsum('tnc,n->t',error[:,:,:3]**2,w))
    v_ref=np.mean(np.einsum('tnc,n->t',truth[:,:,:3]**2,w))
    p_sq=np.mean(np.einsum('tn,n->t',error[:,:,3]**2,w))
    p_ref=np.mean(np.einsum('tn,n->t',(truth[:,:,3]-case['p_ref'][indices,None])**2,w))
    return {'normalized_mse':float((v_sq/norm['velocity_scale']**2+p_sq/norm['pressure_scale']**2)/4),
            'velocity_relative_l2':float(np.sqrt(v_sq/v_ref)),'velocity_component_rmse_declared_m_s':float(np.sqrt(v_sq/3)),
            'pressure_rmse_declared_pa':float(np.sqrt(p_sq)),'pressure_difference_relative_l2':float(np.sqrt(p_sq/p_ref))}


def baselines(case,training,norm):
    shape=(len(case['frames']),len(case['positions']),4)
    zero=np.zeros(shape);zero[:,:,3]=case['p_base'][case['frames']]
    bulk=zero.copy();direction=-case['geometry']['port_normals'][case['inlet']]
    bulk[:,:,:3]=case['speed'][case['frames'],None,None]*direction[None,None,:]
    candidates=[];distances=[];records=[]
    target_centered=case['positions']-case['positions'].mean(axis=0)
    for source in training:
        source_centered=source['positions']-source['positions'].mean(axis=0)
        _,nearest=cKDTree(source_centered).query(target_centered,k=1,workers=1)
        distances.append(float(np.sum(((np.ptp(source['positions'],axis=0)-np.ptp(case['positions'],axis=0))/norm['position_scale'])**2)))
        frames=[];chosen=[]
        for index in case['frames']:
            history=case['speed'][index-np.arange(3)]/norm['velocity_scale']
            scores=[np.sum((source['speed'][j-np.arange(3)]/norm['velocity_scale']-history)**2) for j in source['frames']]
            j=source['frames'][int(np.argmin(scores))];chosen.append(j)
            ratio=float(np.clip(case['speed'][index]/source['speed'][j],-10,10)) if abs(source['speed'][j])>.05*norm['velocity_scale'] else 1.
            value=source['truth'][j,nearest].copy();value[:,:3]*=ratio
            value[:,3]=case['p_base'][index]+(value[:,3]-source['p_base'][j,nearest])
            frames.append(value)
        candidates.append(np.stack(frames));records.append({'case':source['case'],'matched_frames':chosen})
    closest=int(np.argmin(distances))
    result={'boundary_pressure_zero_velocity':zero,'inlet_bulk_velocity':bulk,'mean_training_transfer':np.mean(candidates,axis=0),'closest_geometry_transfer':candidates[closest]}
    if 'directions' in case:
        tangent=zero.copy();tangent[:,:,:3]=case['speed'][case['frames'],None,None]*case['directions'][None,:,:3]
        result['mesh_distance_direction_bulk_velocity']=tangent
    return result,records[closest]


def assess(prediction,case,norm,baseline):
    model=metrics(prediction,case,norm);reference={k:metrics(v,case,norm) for k,v in baseline.items()}
    beats={k:model[k]<min(x[k] for x in reference.values()) for k in ['velocity_relative_l2','pressure_rmse_declared_pa']}
    gates={'beats_all_baselines':all(beats.values()),'velocity_relative_l2_below_0_2':model['velocity_relative_l2']<.2,
           'pressure_difference_relative_l2_below_0_3':model['pressure_difference_relative_l2']<.3}
    report={'case':case['case'],'model':model,'baselines':reference,'beats_each_metric':beats,'validation_gates':gates,
            'conditional_reconstruction_gate_passed':all(gates.values()),'frames':case['frames'],'sampled_interior_nodes':len(case['positions']),
            'boundary_traces_supplied':True,'interior_field_inputs':False,'initial_field_inputs':False,'circulation_predicted':False,
            'pressure_gauge_mode':norm.get('pressure_gauge_mode','legacy_reference_differences'),
            'physical_units_verified':False,'timestamps_verified':False,'independent_patient_accuracy':False,'scientific_acceptance':False}
    return regional.augment_report(report,prediction,case,baseline) if 'regions' in case else report


def export_reference(model,case,norm,prediction,baseline,report,out):
    out.mkdir();record=model.export();record['edge_names']=['mesh_and_boundary'];save(out/'model.json',record)
    save(out/'normalization.json',norm);save(out/'evaluation.json',report)
    source_prediction=prediction.copy();source_prediction[:,:,:3]=prediction[:,:,:3]@case['basis'].T
    np.savez_compressed(out/'predictions.npz',prediction=prediction,truth=case['truth'][case['frames']],
                        prediction_source_frame=source_prediction,truth_source_frame=case['source_truth'][case['frames']],basis=case['basis'],**baseline)
    g=case['graph'];index=case['frames'][len(case['frames'])//2]
    graph_record={'schema':SCHEMA,'nodes':matrix(features(case,g,index,norm)),
                  'edge_sets':[{'name':'mesh_and_boundary','edges':g['edges'].tolist(),'features':matrix(g['attributes'])}]}
    save(out/'graph.json',graph_record);stages=[]
    def emit(stage,value):
        name=f'stage-{len(stages):02}.f32';payload=value.numpy().astype('<f4').tobytes();(out/name).write_bytes(payload)
        stages.append({'stage':stage,'file':name,'shape':list(value.shape),'sha256':sha(out/name)})
    evaluate(record,graph_record,emit)
    with torch.inference_mode():direct=model(features(case,g,index,norm),g['attributes'],g['index']).numpy()
    np.testing.assert_array_equal(direct,np.fromfile(out/stages[-1]['file'],dtype='<f4').reshape(direct.shape))
    save(out/'reference.json',{'schema':SCHEMA,'kind':'conditional_coronary_boundary_research','case':case['case'],'snapshot_index':index,
         'nodes':len(g['positions']),'interior_nodes':g['n'],'port_anchors':g['ports'],'coordinate_frame':case['frame'],
         'basis_columns_in_source_coordinates':case['basis'].tolist(),'trace':stages,'model_sha256':sha(out/'model.json')})


def train(args):
    start=time.monotonic();args.output.mkdir(parents=True,exist_ok=False);shutil.copyfile(__file__,args.output/'train_script.py')
    manifest=json.loads(MANIFEST.read_text());root=Path(manifest['output_root'])
    admission_path=root/'native/validation.json';admission=json.loads(admission_path.read_text())
    assert admission['passed'] and {r['case'] for r in admission['cases']}=={x['case'] for x in manifest['cases'] if x['split']!='evaluation_reserved'}
    for row in admission['cases']:
        assert row['exit_code']==0 and row['source_preparation_sha256']==sha(root/'prepared'/row['case']/'preparation.json')
    assert admission['binary_sha256']==sha('target/release/examples/coronary_boundary_reference')
    cases=[load_case(item,root) for item in manifest['cases'] if item['split']!='evaluation_reserved']
    for c in cases:geometric_frame(c,root,args.coordinate_frame,args.directions,args.port_features)
    training=[c for c in cases if c['split']=='train'];validation=next(c for c in cases if c['split']=='validation')
    norm=normalizer(training)
    if args.boundary_context=='local_return':
        norm['boundary_context']={'mode':'local_return','return_neighbors':args.return_neighbors}
    context_graph.configuration(norm)
    save(args.output/'normalization.json',norm)
    regional_inputs=None;regional_objective=None
    if args.regions is not None:
        regional_inputs=regional.attach(cases,args.regions,MANIFEST,sha(admission_path))
        weights={};records=[]
        for c in training:
            weights[c['case']],record=regional.training_weights(c,norm);records.append(record)
            c['regional_loss_weight']=torch.from_numpy(weights[c['case']])
        np.savez_compressed(args.output/'loss-weights.npz',**weights)
        save(args.output/'regional-objective.json',records)
        regional_objective={name:sha(args.output/name) for name in ['loss-weights.npz','regional-objective.json']}
    for c in cases:
        c['graph']=graph(c,norm)
        target=c['truth'].copy();target[:,:,:3]/=norm['velocity_scale'];target[:,:,3]=(target[:,:,3]-c['p_base'])/norm['pressure_scale']
        c['target']=torch.from_numpy(target.astype(np.float32));c['weight']=torch.from_numpy(c['weights'].astype(np.float32))
    baseline,closest=baselines(validation,training,norm)
    widths={c['graph']['attributes'].shape[1] for c in cases};assert len(widths)==1
    input_width=features(cases[0],cases[0]['graph'],cases[0]['frames'][0],norm).shape[1]
    model=Model(args.hidden,args.processors,input_width,next(iter(widths)))
    with torch.no_grad():model.decoder.layers[-1].weight.zero_();model.decoder.layers[-1].bias.zero_()
    optimizer=torch.optim.Adam(model.parameters(),lr=args.learning_rate);rng=np.random.default_rng(SEED+31)
    config={'schema':'hemo-coronary-boundary-training-v1','manifest_sha256':sha(MANIFEST),'script_sha256':sha(__file__),
            'dependencies_sha256':{name:sha(Path(__file__).with_name(name)) for name in DEPENDENCIES},
            'settings':{k:str(v) if isinstance(v,Path) else v for k,v in vars(args).items()},'seed':SEED,
            'training_cases':[c['case'] for c in training],'validation_case':validation['case'],'reserved_evaluation':'0143_H_CORO_KD',
            'evaluation_assets_loaded':False,'source_sha256':{c['case']:c['source_sha256'] for c in cases},
            'native_admission_sha256':sha(admission_path),'native_admission_before_training':True,
            'native_admission_mtime_unix_ns':admission_path.stat().st_mtime_ns,'training_started_unix_ns':time.time_ns(),
            'feature_definition':'15 geometry/type/normal/area channels; optional 6 mesh-distance/nearest-wall direction channels; 3 inlet mean-speed history channels, 3 outlet pressure-offset history channels, 1 relative source step interval. Uniform time-dependent pressure-reference offsets are excluded.',
            'pressure_gauge_mode':norm['pressure_gauge_mode'],
            'coordinate_frame':args.coordinate_frame,'geometry_directions':args.directions,
            'port_features':None if args.port_features is None else str(args.port_features),
            'boundary_context':norm.get('boundary_context',{'mode':'send_only'}),
            'regions':None if args.regions is None else str(args.regions),'regional_inputs':regional_inputs,
            'regional_objective_sha256':regional_objective,
            'edge_feature_definition':'normalized displacement and Euclidean length; when port features are enabled, append mesh-geodesic distance and its unit gradient away from the attached port at the interior endpoint, in either edge direction; zeros on interior mesh edges',
            'pressure_baseline':'inverse-squared mesh-geodesic-distance blend of outlet mean pressures; reference is outlet-area-weighted mean pressure',
            'objective':'equal-case random sampling; '+('half original volume-weighted MSE and half equal-region relative-field error with training-only RMS floors' if args.regions is not None else 'lumped-volume-weighted interior four-channel MSE')+'. No boundary-node target loss.',
            'selection':('minimum balanced global/regional validation error' if args.regions is not None else 'minimum validation normalized MSE')+' over frames 2 onward, including zero-initialized residual baseline',
            'closest_transfer_source':closest,'parameters':sum(p.numel() for p in model.parameters()),
            'python':platform.python_version(),'numpy':np.__version__,'scipy':scipy.__version__,'torch':torch.__version__,
            'physical_units_verified':False,'timestamps_verified':False,'scientific_acceptance':False}
    save(args.output/'training-config.json',config)
    dependencies=args.output/'dependencies';dependencies.mkdir()
    for name in DEPENDENCIES:shutil.copyfile(Path(__file__).with_name(name),dependencies/name)
    initial=assess(predict(model,validation,norm),validation,norm,baseline)
    history=[{'step':0,'validation':initial,'wall_seconds':time.monotonic()-start}]
    best_score=regional.selection_score(initial);best_step=0;best=copy.deepcopy(model.state_dict())
    print(json.dumps({'event':'initialized','parameters':config['parameters'],'validation':initial}),flush=True)
    for step in range(1,args.steps+1):
        model.train();c=training[int(rng.integers(len(training)))];index=c['frames'][int(rng.integers(len(c['frames'])))];g=c['graph']
        optimizer.zero_grad(set_to_none=True);prediction=model(features(c,g,index,norm),g['attributes'],g['index'])[:g['n']]
        squared=(prediction-c['target'][index]).square()
        loss=(squared*c['regional_loss_weight']).sum()/4 if 'regional_loss_weight' in c else (squared.mean(dim=1)*c['weight']).sum()
        if not torch.isfinite(loss):raise FloatingPointError('nonfinite boundary-conditioned loss')
        loss.backward();torch.nn.utils.clip_grad_norm_(model.parameters(),1.,error_if_nonfinite=True);optimizer.step()
        lr=args.learning_rate*(.1+.9*.5*(1+math.cos(math.pi*step/args.steps)))
        for group in optimizer.param_groups:group['lr']=lr
        if step%args.validate_every==0 or step==args.steps:
            report=assess(predict(model,validation,norm),validation,norm,baseline);score=regional.selection_score(report)
            row={'step':step,'case':c['case'],'frame':index,'loss':loss.item(),'learning_rate':lr,'validation':report,'wall_seconds':time.monotonic()-start};history.append(row)
            if score<best_score:best_score=score;best_step=step;best=copy.deepcopy(model.state_dict())
            (args.output/'progress.json').write_text(json.dumps(history,indent=2,allow_nan=False)+'\n')
            print(json.dumps({'step':step,'validation':report['model'],'selection_score':score,'regional_validation':report.get('regional_validation'),'best_step':best_step,'seconds':row['wall_seconds']}),flush=True)
    model.load_state_dict(best);prediction=predict(model,validation,norm);report=assess(prediction,validation,norm,baseline)
    export_reference(model,validation,norm,prediction,baseline,report,args.output/'validation-reference')
    shutil.copyfile(args.output/'validation-reference/model.json',args.output/'model.json')
    selection={'schema':'hemo-coronary-boundary-selection-v1','selected_step':best_step,'selection_score':best_score,
               'model_sha256':sha(args.output/'model.json'),'normalization_sha256':sha(args.output/'normalization.json'),
               'config_sha256':sha(args.output/'training-config.json'),'report_sha256':sha(args.output/'validation-reference/evaluation.json'),
               'trained_weights_selected':best_step>0,'conditional_reconstruction_gate_passed':report['conditional_reconstruction_gate_passed'],
               'evaluation_assets_loaded':False,'created_unix_ns':time.time_ns(),'full_system_complete':False}
    save(args.output/'selection.json',selection)
    print(json.dumps({'event':'selection_frozen',**selection,'wall_seconds':time.monotonic()-start}),flush=True)


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--manifest',type=Path,default=MANIFEST)
    parser.add_argument('--steps',type=int,default=2000);parser.add_argument('--hidden',type=int,default=32);parser.add_argument('--processors',type=int,default=3)
    parser.add_argument('--validate-every',type=int,default=200);parser.add_argument('--learning-rate',type=float,default=.001);parser.add_argument('--threads',type=int,default=4)
    parser.add_argument('--coordinate-frame',choices=['source','inlet_outlet'],default='source');parser.add_argument('--directions',action='store_true')
    parser.add_argument('--port-features',type=Path,help='checked geometry-only descriptors for each boundary port')
    parser.add_argument('--regions',type=Path,help='checked published regions for training loss and stricter validation; never inference features')
    parser.add_argument('--boundary-context',choices=['send_only','local_return'],default='send_only')
    parser.add_argument('--return-neighbors',type=int,default=256,help='maximum geometry-nearest interior messages per port, for local_return')
    args=parser.parse_args();MANIFEST=args.manifest
    if not(1<=args.steps<=10000 and 8<=args.hidden<=64 and 1<=args.processors<=8 and 1<=args.threads<=8 and 1<=args.validate_every<=args.steps and 0<args.learning_rate<=.01 and 1<=args.return_neighbors<=1024):parser.error('invalid training bounds')
    torch.set_num_threads(args.threads);torch.manual_seed(SEED);np.random.seed(SEED);torch.use_deterministic_algorithms(True)
    train(args)
