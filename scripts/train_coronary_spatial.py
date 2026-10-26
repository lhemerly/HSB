#!/usr/bin/env python3
"""Matched plain/Fourier residual decoders over an unchanged frozen response model."""
import argparse
import copy
import json
import math
from pathlib import Path
import platform
import shutil
import time

import numpy as np
import torch

import coronary_spatial_response as spatial
import coronary_response_operator as original
import coronary_regional_weights as gates
import diagnose_coronary_representation as io
import refine_coronary_features as preparation
import train_coronary_boundary as pipeline
import train_coronary_response as base
from prepare_coronary_reference import sha

INITIAL = Path('data/coronary-feature-validation/fit')
ADDED = ['coronary_spatial_response.py', 'train_coronary_spatial.py', 'validate_coronary_spatial.py']
SEED = 20261026


def binding():
    contract = io.read(INITIAL/'contract.json'); selected = io.read(INITIAL/'selection.json')
    for name in ['contract','normalization','model']:
        assert sha(INITIAL/(name+'.json')) == selected[name+'_sha256']
    assert io.read(INITIAL/'completion.json')['sources_unchanged']
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(INITIAL/'sources'/Path(path).name)
    return contract, selected, {name:sha(INITIAL/name) for name in ['contract.json','selection.json','completion.json','normalization.json','model.json']}


def prepare():
    contract, selected, frozen = binding()
    _, previous, config, manifest, source, cases, norm, _ = preparation.prepare()
    assert previous == contract['initial_sha256'] and norm == io.read(INITIAL/'normalization.json')
    return selected, frozen, config, manifest, source, cases, norm, io.read(INITIAL/'model.json')


def assess(model, contexts, cases, norm, directory, step):
    for case in cases: case['response_graph'] = contexts[case['case']]
    report = base.assess_training(model, cases, norm, directory, step)
    report['absolute_gate'] = gates.absolute_gate(report['cases'])
    return report


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True);parser.add_argument('--steps',type=int,default=3000)
    parser.add_argument('--report-every',type=int,default=250)
    args=parser.parse_args();assert 1<=args.steps<=6000 and 1<=args.report_every<=args.steps
    args.output.mkdir(parents=True,exist_ok=False)
    torch.set_num_threads(4);torch.manual_seed(SEED);torch.use_deterministic_algorithms(True);started=time.monotonic()
    previous, initial_selection, initial = binding();sources=dict(previous['sources_sha256'])
    for name in ADDED:sources['scripts/'+name]=sha('scripts/'+name)
    frozen=args.output/'sources';frozen.mkdir()
    for path in sources:shutil.copyfile(path,frozen/Path(path).name)
    contract={'schema':'hemo-coronary-spatial-training-v1','created_unix_ns':time.time_ns(),
        'initial':str(INITIAL),'initial_sha256':initial,'sources_sha256':sources,'steps_per_arm':args.steps,
        'report_every':args.report_every,'seed':SEED,'arms':spatial.MODES,'hidden':128,
        'frequencies':spatial.FREQUENCIES,'channels':spatial.CHANNELS,
        'initialization':'identical residual weights per arm; zero final layers; frozen original model, geometry latents and base kernels',
        'control':'same MLP shapes and raw geometry/latent inputs; Fourier channels zeroed in plain arm',
        'objective':'unchanged equal-case ordinary global/regional loss and original 10% scale floor',
        'optimizer':'fresh Adam per arm; nonlinear-prefix lr .001 and final-head lr .0001; both cosine to one tenth; gradient clipping 1; paired same-case complete trajectories',
        'selection':'fixed endpoints; among absolute-training-gate passing arms minimum ordinary score, then name; otherwise minimum score retained as rejected diagnostic',
        'validation_policy':'at most one frozen training-passing candidate; existing validation gates and baselines unchanged',
        'python':platform.python_version(),'torch':torch.__version__,'numpy':np.__version__,
        'validation_assets_loaded':False,'evaluation_assets_loaded':False,'scientific_acceptance':False,
        'physical_units_verified':False,'timestamps_verified':False}
    io.save(args.output/'contract.json',contract)
    _,bound,config,manifest,source,cases,norm,record=prepare();assert bound==initial
    io.save(args.output/'normalization.json',norm)
    graphs={c['case']:c['response_graph'] for c in cases}
    prototype=spatial.SpatialResponse(record,'plain',128);prototype.zero_response();template=prototype.export()
    io.save(args.output/'initial-model.json',template)
    models={};optimizers={};contexts={};histories={};cache_records={}
    for mode in spatial.MODES:
        directory=args.output/mode;directory.mkdir();(directory/'contexts').mkdir()
        value=copy.deepcopy(template);value['feature_mode']=mode
        model=spatial.load_model(value);models[mode]=model
        io.save(directory/'initial-model.json',model.export())
        prefixes=[p for decoder in [model.flow_decoder,model.pressure_decoder] for layer in decoder.layers[:-1] for p in layer.parameters()]
        final=[p for decoder in [model.flow_decoder,model.pressure_decoder] for p in decoder.layers[-1].parameters()]
        optimizers[mode]=torch.optim.Adam([{'params':prefixes,'lr':.001,'initial_lr':.001},
                                          {'params':final,'lr':.0001,'initial_lr':.0001}])
        contexts[mode]={};cache_records[mode]=[]
        for case in cases:
            context=model.context(graphs[case['case']]);contexts[mode][case['case']]=context
            path=directory/'contexts'/(case['case']+'.npz')
            np.savez_compressed(path,**{k:v.numpy() for k,v in context.items() if isinstance(v,torch.Tensor)})
            cache_records[mode].append({'case':case['case'],'sha256':sha(path),'base_fingerprint':context['base_fingerprint']})
        histories[mode]=[assess(model,contexts[mode],cases,norm,directory,0)]
        assert histories[mode][0]['cases']==initial_selection['report']['cases']
        with np.load(directory/'prediction-0000.npz') as a,np.load(INITIAL/f"prediction-{initial_selection['selected_step']:04}.npz") as b:
            for case in cases:np.testing.assert_array_equal(a[case['case']],b[case['case']])
    io.save(args.output/'contexts.json',cache_records)
    rng=np.random.default_rng(SEED);schedule=[]
    while len(schedule)<args.steps:schedule.extend(rng.permutation(len(cases)).tolist())
    schedule=schedule[:args.steps]
    for step,index in enumerate(schedule,1):
        case=cases[index]
        for mode in spatial.MODES:
            model=models[mode];optimizer=optimizers[mode];model.train();optimizer.zero_grad(set_to_none=True)
            pred=model(contexts[mode][case['case']],*case['response_conditions'])
            loss=((pred-case['target']).square()*case['loss_weight'][None]).sum(dim=(1,2)).mean()/4
            assert torch.isfinite(loss);loss.backward()
            assert all(p.grad is None for p in model.base.parameters())
            torch.nn.utils.clip_grad_norm_([p for p in model.parameters() if p.requires_grad],1.,error_if_nonfinite=True)
            optimizer.step()
            for group in optimizer.param_groups:group['lr']=group['initial_lr']*(.1+.9*.5*(1+math.cos(math.pi*step/args.steps)))
        if step%args.report_every==0 or step==args.steps:
            summaries={}
            for mode in spatial.MODES:
                row=assess(models[mode],contexts[mode],cases,norm,args.output/mode,step)
                row['wall_seconds']=time.monotonic()-started;histories[mode].append(row)
                (args.output/mode/'progress.json').write_text(json.dumps(histories[mode],indent=2,allow_nan=False)+'\n')
                summaries[mode]={'score':row['training_score'],'gate':row['absolute_gate'],
                                 'global_velocity':[x['metrics']['global']['velocity_relative_l2'] for x in row['cases']]}
            print(json.dumps({'step':step,'arms':summaries,'seconds':time.monotonic()-started}),flush=True)
    endpoints={}
    for mode,model in models.items():
        assert model.base.export()==record
        path=args.output/mode/'model.json';io.save(path,model.export());restored=spatial.load_model(io.read(path))
        with np.load(args.output/mode/f'prediction-{args.steps:04}.npz') as saved:
            for case in cases:
                case['response_graph']=restored.context(graphs[case['case']])
                np.testing.assert_array_equal(original.predict(restored,case,norm),saved[case['case']])
        endpoints[mode]={'model_sha256':sha(path),'initial_model_sha256':sha(args.output/mode/'initial-model.json'),'report':histories[mode][-1]}
    passing=[name for name,x in endpoints.items() if x['report']['absolute_gate']['passed']]
    chosen=min(passing or spatial.MODES,key=lambda n:(endpoints[n]['report']['training_score'],n))
    shutil.copyfile(args.output/chosen/'model.json',args.output/'model.json')
    io.save(args.output/'selection.json',{'created_unix_ns':time.time_ns(),'selected':chosen,'endpoints':endpoints,
        'model_sha256':sha(args.output/'model.json'),'normalization_sha256':sha(args.output/'normalization.json'),
        'contract_sha256':sha(args.output/'contract.json'),'initial_model_sha256':sha(args.output/'initial-model.json'),'case_schedule':schedule,
        'validation_assets_loaded':False,'evaluation_assets_loaded':False,'scientific_acceptance':False})
    validation=None
    if endpoints[chosen]['report']['absolute_gate']['passed']:
        model=models[chosen];case=base.load_case(next(x for x in manifest['cases'] if x['split']=='validation'),source,config)
        pipeline.regional.attach(cases+[case],Path(config['regions']),pipeline.MANIFEST,config['native_admission_sha256'])
        case['response_graph']=model.context(original.prepare_graph(case,norm))
        pred=original.predict(model,case,norm);baselines,_=pipeline.baselines(case,cases,norm)
        validation=pipeline.assess(pred,case,norm,baselines)
        np.savez_compressed(args.output/'validation-predictions.npz',prediction=pred,**baselines);io.save(args.output/'validation.json',validation)
    assert sources=={p:sha(p) for p in sources} and initial==binding()[2]
    assert not list(source.rglob('*0143*'))
    io.save(args.output/'completion.json',{'finished_unix_ns':time.time_ns(),'selected':chosen,'sources_unchanged':True,
        'initial_unchanged':True,'base_models_unchanged':True,'validation_assets_loaded':validation is not None,
        'validation_gate_passed':validation is not None and validation['conditional_reconstruction_gate_passed'],
        'evaluation_assets_loaded':False,'scientific_acceptance':False,'wall_seconds':time.monotonic()-started})


if __name__=='__main__':main()
