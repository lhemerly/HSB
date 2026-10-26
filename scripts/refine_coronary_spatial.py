#!/usr/bin/env python3
"""Full-batch refinement of matched spatial decoders with frozen base geometry."""
import argparse
import json
from pathlib import Path
import platform
import shutil
import time

import numpy as np
import torch

import coronary_response_operator as response
import coronary_spatial_response as spatial
import diagnose_coronary_representation as io
import train_coronary_boundary as pipeline
import train_coronary_response as base
import train_coronary_spatial as preparation
from prepare_coronary_reference import sha

INITIAL = Path('data/coronary-spatial-fit-validation/fit')
ADDED = ['refine_coronary_spatial.py', 'validate_coronary_spatial_refinement.py']
SETTINGS = {'lr': 1., 'max_iter': 1, 'max_eval': 8, 'tolerance_grad': 1e-9,
            'tolerance_change': 1e-12, 'history_size': 20, 'line_search_fn': 'strong_wolfe'}


def binding():
    contract = io.read(INITIAL/'contract.json')
    selection = io.read(INITIAL/'selection.json')
    done = io.read(INITIAL/'completion.json')
    for name in ['contract', 'normalization', 'model']:
        assert sha(INITIAL/(name+'.json')) == selection[name+'_sha256']
    assert done['sources_unchanged'] and done['base_models_unchanged']
    for mode in spatial.MODES:
        assert sha(INITIAL/mode/'model.json') == selection['endpoints'][mode]['model_sha256']
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(INITIAL/'sources'/Path(path).name)
    paths = ['contract.json', 'selection.json', 'completion.json', 'normalization.json',
             'model.json', 'contexts.json'] + [m+'/model.json' for m in spatial.MODES]
    return contract, selection, {name: sha(INITIAL/name) for name in paths}


def prepare():
    contract, selected, frozen = binding()
    _, previous, config, manifest, source, cases, norm, record = preparation.prepare()
    assert previous == contract['initial_sha256'] and norm == io.read(INITIAL/'normalization.json')
    models = {mode: spatial.load_model(io.read(INITIAL/mode/'model.json')) for mode in spatial.MODES}
    assert all(m.base.export() == record for m in models.values())
    return selected, frozen, config, manifest, source, cases, norm, models


def objective_backward(model, contexts, cases):
    """Accumulate the equal-case ordinary field gradient; caller clears gradients."""
    assert cases
    total = 0.
    for case in cases:
        pred = model(contexts[case['case']], *case['response_conditions'])
        loss = ((pred-case['target']).square()*case['loss_weight'][None]).sum(dim=(1, 2)).mean()/(4*len(cases))
        assert torch.isfinite(loss)
        loss.backward()
        total += float(loss.detach())
    assert all(p.grad is None for p in model.base.parameters())
    assert all(p.grad is not None and torch.isfinite(p.grad).all() for p in model.parameters() if p.requires_grad)
    return total


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--steps', type=int, default=500)
    parser.add_argument('--report-every', type=int, default=50)
    args = parser.parse_args()
    assert 1 <= args.steps <= 2000 and 1 <= args.report_every <= args.steps
    args.output.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(4)
    torch.use_deterministic_algorithms(True)
    started = time.monotonic()
    previous, selected, initial = binding()
    sources = dict(previous['sources_sha256'])
    for name in ADDED:
        sources['scripts/'+name] = sha('scripts/'+name)
    (args.output/'sources').mkdir()
    for path in sources:
        shutil.copyfile(path, args.output/'sources'/Path(path).name)
    contract = {'schema': 'hemo-coronary-spatial-refinement-v1', 'created_unix_ns': time.time_ns(),
                'initial': str(INITIAL), 'initial_sha256': initial, 'sources_sha256': sources,
                'steps_per_arm': args.steps, 'report_every': args.report_every, 'arms': spatial.MODES,
                'optimizer': 'torch.optim.LBFGS', 'optimizer_settings': SETTINGS,
                'objective': 'equal-case full-batch ordinary global/regional field loss, float32 network/targets/weights',
                'frozen': 'all base model parameters, geometry contexts, feature mode, normalization and inputs',
                'selection': 'fixed final optimizer-call endpoints; among training-gate passers minimum ordinary score then name; otherwise rejected minimum score',
                'validation_policy': 'at most one frozen training-passing candidate; existing validation gates unchanged',
                'python': platform.python_version(), 'torch': torch.__version__, 'numpy': np.__version__,
                'validation_assets_loaded': False, 'evaluation_assets_loaded': False, 'scientific_acceptance': False,
                'physical_units_verified': False, 'timestamps_verified': False}
    io.save(args.output/'contract.json', contract)
    _, current, config, manifest, source, cases, norm, models = prepare()
    assert current == initial
    io.save(args.output/'normalization.json', norm)
    graphs = {c['case']: c['response_graph'] for c in cases}
    contexts = {}; histories = {}; optimizers = {}; trainable = {}; calls = {}
    cached = io.read(INITIAL/'contexts.json')
    for mode, model in models.items():
        directory = args.output/mode
        directory.mkdir()
        io.save(directory/'initial-model.json', model.export())
        contexts[mode] = {c['case']: model.context(graphs[c['case']]) for c in cases}
        for case, item in zip(cases, cached[mode], strict=True):
            assert item['case'] == case['case']
            path = INITIAL/mode/'contexts'/(case['case']+'.npz')
            assert sha(path) == item['sha256']
            with np.load(path) as saved:
                for key in saved.files:
                    np.testing.assert_array_equal(contexts[mode][case['case']][key], saved[key])
        row = preparation.assess(model, contexts[mode], cases, norm, directory, 0)
        assert row['cases'] == selected['endpoints'][mode]['report']['cases']
        with np.load(directory/'prediction-0000.npz') as a, np.load(INITIAL/mode/f"prediction-{previous['steps_per_arm']:04}.npz") as b:
            for case in cases:
                np.testing.assert_array_equal(a[case['case']], b[case['case']])
        histories[mode] = [row]
        trainable[mode] = [p for p in model.parameters() if p.requires_grad]
        optimizers[mode] = torch.optim.LBFGS(trainable[mode], **SETTINGS)
        calls[mode] = 0
    for step in range(1, args.steps+1):
        for mode, model in models.items():
            model.train()
            optimizer = optimizers[mode]
            def closure():
                calls[mode] += 1
                optimizer.zero_grad(set_to_none=True)
                return objective_backward(model, contexts[mode], cases)
            optimizer.step(closure)
            assert all(torch.isfinite(p).all() for p in trainable[mode])
        if step % args.report_every == 0 or step == args.steps:
            summaries = {}
            for mode, model in models.items():
                row = preparation.assess(model, contexts[mode], cases, norm, args.output/mode, step)
                state = optimizers[mode].state[trainable[mode][0]]
                assert calls[mode] == state['func_evals']
                row.update(closure_calls=calls[mode], optimizer_iterations=state['n_iter'],
                           optimizer_evaluations=state['func_evals'], wall_seconds=time.monotonic()-started)
                histories[mode].append(row)
                (args.output/mode/'progress.json').write_text(json.dumps(histories[mode], indent=2, allow_nan=False)+'\n')
                summaries[mode] = {'score': row['training_score'], 'gate': row['absolute_gate'],
                                   'closure_calls': calls[mode], 'optimizer_iterations': state['n_iter'],
                                   'global_velocity': [c['metrics']['global']['velocity_relative_l2'] for c in row['cases']]}
            print(json.dumps({'step': step, 'arms': summaries, 'seconds': time.monotonic()-started}), flush=True)
    endpoints = {}
    for mode, model in models.items():
        directory = args.output/mode
        assert model.base.export() == io.read(directory/'initial-model.json')['base']
        io.save(directory/'model.json', model.export())
        restored = spatial.load_model(io.read(directory/'model.json'))
        with np.load(directory/f'prediction-{args.steps:04}.npz') as saved:
            for case in cases:
                case['response_graph'] = restored.context(graphs[case['case']])
                np.testing.assert_array_equal(response.predict(restored, case, norm), saved[case['case']])
        endpoints[mode] = {'model_sha256': sha(directory/'model.json'),
                           'initial_model_sha256': sha(directory/'initial-model.json'), 'report': histories[mode][-1]}
    passing = [m for m, x in endpoints.items() if x['report']['absolute_gate']['passed']]
    chosen = min(passing or spatial.MODES, key=lambda m: (endpoints[m]['report']['training_score'], m))
    shutil.copyfile(args.output/chosen/'model.json', args.output/'model.json')
    io.save(args.output/'selection.json', {'created_unix_ns': time.time_ns(), 'selected': chosen, 'endpoints': endpoints,
        'selected_step': args.steps, 'model_sha256': sha(args.output/'model.json'),
        'normalization_sha256': sha(args.output/'normalization.json'), 'contract_sha256': sha(args.output/'contract.json'),
        'validation_assets_loaded': False, 'evaluation_assets_loaded': False, 'scientific_acceptance': False})
    validation = None
    if endpoints[chosen]['report']['absolute_gate']['passed']:
        model = models[chosen]
        case = base.load_case(next(x for x in manifest['cases'] if x['split'] == 'validation'), source, config)
        pipeline.regional.attach(cases+[case], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        case['response_graph'] = model.context(response.prepare_graph(case, norm))
        pred = response.predict(model, case, norm); baselines, _ = pipeline.baselines(case, cases, norm)
        validation = pipeline.assess(pred, case, norm, baselines)
        np.savez_compressed(args.output/'validation-predictions.npz', prediction=pred, **baselines)
        io.save(args.output/'validation.json', validation)
    assert sources == {p: sha(p) for p in sources} and initial == binding()[2]
    assert not list(source.rglob('*0143*'))
    io.save(args.output/'completion.json', {'finished_unix_ns': time.time_ns(), 'selected': chosen, 'selected_step': args.steps,
        'closure_calls': calls, 'sources_unchanged': True, 'initial_unchanged': True, 'base_models_unchanged': True,
        'validation_assets_loaded': validation is not None,
        'validation_gate_passed': validation is not None and validation['conditional_reconstruction_gate_passed'],
        'evaluation_assets_loaded': False, 'scientific_acceptance': False, 'wall_seconds': time.monotonic()-started})


if __name__ == '__main__':
    main()
