#!/usr/bin/env python3
"""Deterministic full-batch nonlinear refinement after a frozen-feature head solve."""
import argparse
import json
from pathlib import Path
import platform
import shutil
import time

import numpy as np
import torch

import coronary_response_operator as response
import coronary_regional_weights as gates
import diagnose_coronary_representation as io
import fit_coronary_linear_heads as heads
import train_coronary_boundary as pipeline
import train_coronary_response as base
from prepare_coronary_reference import sha

INITIAL = Path('data/coronary-heads-validation/fit')
ADDED = ['refine_coronary_features.py', 'validate_coronary_refinement.py']


def binding():
    contract = io.read(INITIAL/'contract.json'); selected = io.read(INITIAL/'selection.json')
    for name in ['contract','normalization','model']:
        assert sha(INITIAL/(name+'.json')) == selected[name+'_sha256']
    assert io.read(INITIAL/'completion.json')['sources_unchanged']
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(INITIAL/'sources'/Path(path).name)
    return contract, selected, {name: sha(INITIAL/name) for name in ['contract.json','selection.json','completion.json','model.json','normalization.json']}


def prepare():
    contract, selected, frozen = binding()
    _, control, config, manifest, source, cases, norm, _ = heads.prepare()
    assert control == contract['control_sha256'] and norm == io.read(INITIAL/'normalization.json')
    return selected, frozen, config, manifest, source, cases, norm, response.load_model(io.read(INITIAL/'model.json'))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--steps', type=int, default=300)
    parser.add_argument('--report-every', type=int, default=25)
    args = parser.parse_args(); assert 1 <= args.steps <= 1000 and 1 <= args.report_every <= args.steps
    args.output.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(4); torch.use_deterministic_algorithms(True); started = time.monotonic()
    previous, selected, initial = binding(); sources = dict(previous['sources_sha256'])
    for name in ADDED: sources['scripts/'+name] = sha('scripts/'+name)
    frozen = args.output/'sources'; frozen.mkdir()
    for path in sources: shutil.copyfile(path, frozen/Path(path).name)
    settings = {'lr': 1., 'max_iter': 1, 'max_eval': 8, 'tolerance_grad': 1e-9,
                'tolerance_change': 1e-12, 'history_size': 20, 'line_search_fn': 'strong_wolfe'}
    contract = {'schema':'hemo-coronary-feature-refinement-v1','created_unix_ns':time.time_ns(),
        'initial':str(INITIAL),'initial_sha256':initial,'sources_sha256':sources,
        'steps':args.steps,'report_every':args.report_every,'optimizer':'torch.optim.LBFGS','optimizer_settings':settings,
        'objective':'full batch of all training cases, ordinary unchanged global/regional field loss, float32 network/targets/weights',
        'selection':'fixed final optimizer-call endpoint; no intermediate report selection',
        'validation_policy':'one frozen candidate only if every global/regional absolute training gate passes; existing validation gates unchanged',
        'python':platform.python_version(),'torch':torch.__version__,'numpy':np.__version__,
        'validation_assets_loaded':False,'evaluation_assets_loaded':False,'scientific_acceptance':False,
        'physical_units_verified':False,'timestamps_verified':False}
    io.save(args.output/'contract.json',contract)
    _, current, config, manifest, source, cases, norm, model = prepare(); assert current == initial
    io.save(args.output/'normalization.json',norm)
    initial_report = base.assess_training(model,cases,norm,args.output,0)
    assert initial_report['cases'] == selected['reports'][selected['selected']]['cases']
    with np.load(args.output/'prediction-0000.npz') as a, np.load(INITIAL/selected['selected']/'prediction-0000.npz') as b:
        for case in cases: np.testing.assert_array_equal(a[case['case']],b[case['case']])
    initial_report['absolute_gate']=gates.absolute_gate(initial_report['cases']); history=[initial_report]
    optimizer=torch.optim.LBFGS(model.parameters(),**settings); calls=0
    def closure():
        nonlocal calls
        calls+=1; optimizer.zero_grad(set_to_none=True); total=0.
        for case in cases:
            pred=model(case['response_graph'],*case['response_conditions'])
            loss=((pred-case['target']).square()*case['loss_weight'][None]).sum(dim=(1,2)).mean()/(4*len(cases))
            assert torch.isfinite(loss); loss.backward(); total+=float(loss.detach())
        assert all(p.grad is not None and torch.isfinite(p.grad).all() for p in model.parameters())
        return total
    first=next(model.parameters())
    for step in range(1,args.steps+1):
        model.train(); optimizer.step(closure)
        assert all(torch.isfinite(p).all() for p in model.parameters())
        if step % args.report_every==0 or step==args.steps:
            row=base.assess_training(model,cases,norm,args.output,step); row['absolute_gate']=gates.absolute_gate(row['cases'])
            row.update(closure_calls=calls,optimizer_iterations=optimizer.state[first]['n_iter'],
                       optimizer_evaluations=optimizer.state[first]['func_evals'],wall_seconds=time.monotonic()-started)
            history.append(row);(args.output/'progress.json').write_text(json.dumps(history,indent=2,allow_nan=False)+'\n')
            print(json.dumps({'step':step,'score':row['training_score'],'gate':row['absolute_gate'],'closure_calls':calls,
                             'global_velocity':[x['metrics']['global']['velocity_relative_l2'] for x in row['cases']],
                             'seconds':row['wall_seconds']}),flush=True)
    io.save(args.output/'model.json',model.export())
    restored=response.load_model(io.read(args.output/'model.json'))
    with np.load(args.output/f'prediction-{args.steps:04}.npz') as saved:
        for case in cases:np.testing.assert_array_equal(response.predict(restored,case,norm),saved[case['case']])
    chosen=history[-1]
    io.save(args.output/'selection.json',{'created_unix_ns':time.time_ns(),'selected_step':args.steps,'report':chosen,
        'model_sha256':sha(args.output/'model.json'),'normalization_sha256':sha(args.output/'normalization.json'),
        'contract_sha256':sha(args.output/'contract.json'),'validation_assets_loaded':False,'evaluation_assets_loaded':False,'scientific_acceptance':False})
    validation=None
    if chosen['absolute_gate']['passed']:
        case=base.load_case(next(x for x in manifest['cases'] if x['split']=='validation'),source,config)
        pipeline.regional.attach(cases+[case],Path(config['regions']),pipeline.MANIFEST,config['native_admission_sha256'])
        case['response_graph']=response.prepare_graph(case,norm)
        pred=response.predict(model,case,norm);baselines,_=pipeline.baselines(case,cases,norm)
        validation=pipeline.assess(pred,case,norm,baselines)
        np.savez_compressed(args.output/'validation-predictions.npz',prediction=pred,**baselines);io.save(args.output/'validation.json',validation)
    assert sources=={p:sha(p) for p in sources} and initial==binding()[2]
    assert not list(source.rglob('*0143*')) and calls==optimizer.state[first]['func_evals']
    io.save(args.output/'completion.json',{'finished_unix_ns':time.time_ns(),'sources_unchanged':True,'initial_unchanged':True,
        'selected_step':args.steps,'closure_calls':calls,'optimizer_iterations':optimizer.state[first]['n_iter'],
        'validation_assets_loaded':validation is not None,'validation_gate_passed':validation is not None and validation['conditional_reconstruction_gate_passed'],
        'evaluation_assets_loaded':False,'scientific_acceptance':False,'wall_seconds':time.monotonic()-started})


if __name__=='__main__':main()
