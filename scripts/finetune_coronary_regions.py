#!/usr/bin/env python3
"""Matched continuations isolating the regional scale floor in training loss.

Both arms start from the same frozen response model and use identical fresh
optimizers, case schedules and fixed update counts. Only the training weights
differ. Compare fixed endpoints; a predeclared common absolute criterion chooses
at most one candidate for validation. Reserved evaluation is never loaded.
"""
import argparse
import json
import math
from pathlib import Path
import shutil
import time

import numpy as np
import torch

import coronary_regional_weights as weights
import coronary_response_operator as response
import diagnose_coronary_representation as io
import train_coronary_boundary as pipeline
import train_coronary_response as base
from prepare_coronary_reference import sha

ARMS = {'control': .1, 'relative': .01}
SEED = 20261026
INITIAL = Path('data/coronary-response-validation/fit')


def initial_binding(path):
    selection = io.read(path/'selection.json'); contract = io.read(path/'contract.json')
    for name, key in [('model.json', 'model_sha256'), ('normalization.json', 'normalization_sha256'), ('contract.json', 'contract_sha256')]:
        assert sha(path/name) == selection[key]
    assert io.read(path/'completion.json')['sources_unchanged']
    for source, expected in contract['source_sha256'].items():
        assert sha(path/'sources'/Path(source).name) == expected
        if Path(source).name != 'validate_coronary_response.py':
            assert sha(source) == expected, 'initial fit runtime sources changed'
    binding = {name: sha(path/name) for name in ['model.json', 'normalization.json', 'selection.json', 'contract.json', 'completion.json', 'progress.json']}
    return contract, selection, binding


def prepare(initial):
    prior, selection, binding = initial_binding(initial)
    config, manifest, root = base.setup(Path(prior['source_fit']))
    cases = [base.load_case(item, root, config) for item in manifest['cases'] if item['split'] == 'train']
    norm = pipeline.normalizer(cases)
    assert norm == io.read(initial/'normalization.json')
    base.attach_training(cases, config, norm)
    return prior, selection, binding, config, manifest, root, cases, norm


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--initial', type=Path, default=INITIAL)
    parser.add_argument('--steps', type=int, default=2000)
    parser.add_argument('--report-every', type=int, default=100)
    args = parser.parse_args()
    assert 1 <= args.steps <= 6000 and 1 <= args.report_every <= args.steps
    args.output.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(4); torch.manual_seed(SEED); torch.use_deterministic_algorithms(True)
    started = time.monotonic()
    prior, original_selection, binding = initial_binding(args.initial)
    sources = dict(prior['source_sha256'])
    for name in ['coronary_regional_weights.py', 'finetune_coronary_regions.py', 'validate_coronary_finetune.py']:
        sources['scripts/'+name] = sha(Path('scripts')/name)
    # The previously corrected non-training auditor has its own current version.
    sources = {p: sha(p) for p in sources}
    frozen = args.output/'sources'; frozen.mkdir()
    for source in sources:
        shutil.copyfile(source, frozen/Path(source).name)
    contract = {'schema': 'hemo-coronary-regional-continuation-v1', 'created_unix_ns': time.time_ns(),
        'initial': str(args.initial), 'initial_sha256': binding, 'sources_sha256': sources,
        'steps_per_arm': args.steps, 'report_every': args.report_every, 'seed': SEED, 'arms': ARMS,
        'initial_learning_rate': .0003, 'scheduler': 'cosine to one tenth', 'gradient_clip': 1.,
        'optimizer': 'fresh Adam per arm; default betas and epsilon',
        'schedule': 'paired same-case updates, full trajectories; repeated shuffled complete case cycles',
        'selection': 'fixed final update per arm; among absolute-gate passing arms, smallest common maximum-threshold ratio, then arm name',
        'validation_policy': 'at most one frozen candidate; unchanged baseline and absolute validation gates',
        'evaluation_assets_loaded': False, 'physical_units_verified': False, 'timestamps_verified': False,
        'scientific_acceptance': False}
    io.save(args.output/'contract.json', contract)
    _, _, _, config, manifest, root, cases, norm = prepare(args.initial)
    io.save(args.output/'normalization.json', norm)
    models = {}; optimizers = {}; arm_weights = {}; histories = {}
    record = io.read(args.initial/'model.json')
    for name, floor in ARMS.items():
        directory = args.output/name; directory.mkdir()
        models[name] = response.load_model(record)
        optimizers[name] = torch.optim.Adam(models[name].parameters(), lr=.0003)
        assert not optimizers[name].state and models[name].export() == record
        rows = []; arm_weights[name] = {}
        for case in cases:
            w, row = weights.fit(case, norm, floor)
            arm_weights[name][case['case']] = torch.from_numpy(w)
            rows.append(row)
        np.savez_compressed(directory/'loss-weights.npz', **{k:v.numpy() for k,v in arm_weights[name].items()})
        io.save(directory/'weight-fit.json', rows)
        for case in cases:
            case['loss_weight'] = arm_weights[name][case['case']]
        report = base.assess_training(models[name], cases, norm, directory, 0)
        report['absolute_gate'] = weights.absolute_gate(report['cases'])
        histories[name] = [report]
        with np.load(args.initial/f"prediction-{original_selection['selected_step']:04}.npz", allow_pickle=False) as previous, \
             np.load(directory/'prediction-0000.npz', allow_pickle=False) as current:
            for case in cases:
                np.testing.assert_array_equal(current[case['case']], previous[case['case']])
    rng = np.random.default_rng(SEED); schedule = []
    while len(schedule) < args.steps:
        schedule.extend(rng.permutation(len(cases)).tolist())
    schedule = schedule[:args.steps]
    for step, index in enumerate(schedule, 1):
        case = cases[index]
        for name in ARMS:
            model = models[name]; optimizer = optimizers[name]
            model.train(); optimizer.zero_grad(set_to_none=True)
            pred = model(case['response_graph'], *case['response_conditions'])
            loss = ((pred-case['target']).square()*arm_weights[name][case['case']][None]).sum(dim=(1, 2)).mean()/4
            assert torch.isfinite(loss)
            loss.backward(); torch.nn.utils.clip_grad_norm_(model.parameters(), 1., error_if_nonfinite=True)
            optimizer.step()
            for group in optimizer.param_groups:
                group['lr'] = .0003*(.1+.9*.5*(1+math.cos(math.pi*step/args.steps)))
        if step % args.report_every == 0 or step == args.steps:
            summary = {}
            for name in ARMS:
                for case in cases:
                    case['loss_weight'] = arm_weights[name][case['case']]
                row = base.assess_training(models[name], cases, norm, args.output/name, step)
                row['absolute_gate'] = weights.absolute_gate(row['cases'])
                row['wall_seconds'] = time.monotonic()-started
                histories[name].append(row)
                (args.output/name/'progress.json').write_text(json.dumps(histories[name], indent=2, allow_nan=False)+'\n')
                summary[name] = {'loss': row['training_score'], 'absolute_gate': row['absolute_gate'],
                    'global_velocity': [c['metrics']['global']['velocity_relative_l2'] for c in row['cases']]}
            print(json.dumps({'step': step, 'arms': summary, 'seconds': time.monotonic()-started}), flush=True)
    endpoints = {}
    for name, model in models.items():
        path = args.output/name/'model.json'; io.save(path, model.export())
        restored = response.load_model(io.read(path))
        with np.load(args.output/name/f'prediction-{args.steps:04}.npz', allow_pickle=False) as final:
            for case in cases:
                np.testing.assert_array_equal(response.predict(restored, case, norm), final[case['case']])
        endpoints[name] = {'model_sha256': sha(path), 'step': args.steps,
            'absolute_gate': histories[name][-1]['absolute_gate'], 'report': histories[name][-1]}
    candidates = [name for name in ARMS if endpoints[name]['absolute_gate']['passed']]
    chosen = min(candidates, key=lambda name: (endpoints[name]['absolute_gate']['maximum_threshold_ratio'], name)) if candidates else None
    selection = {'created_unix_ns': time.time_ns(), 'contract_sha256': sha(args.output/'contract.json'),
        'normalization_sha256': sha(args.output/'normalization.json'), 'endpoints': endpoints,
        'selected_arm': chosen, 'case_schedule': schedule, 'validation_assets_loaded': False,
        'evaluation_assets_loaded': False, 'scientific_acceptance': False}
    io.save(args.output/'selection.json', selection)
    validation = None
    if chosen is not None:
        item = next(item for item in manifest['cases'] if item['split'] == 'validation')
        case = base.load_case(item, root, config)
        pipeline.regional.attach(cases+[case], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        case['response_graph'] = response.prepare_graph(case, norm)
        pred = response.predict(models[chosen], case, norm)
        baselines, _ = pipeline.baselines(case, cases, norm)
        validation = pipeline.assess(pred, case, norm, baselines)
        np.savez_compressed(args.output/'validation-predictions.npz', prediction=pred, **baselines)
        io.save(args.output/'validation.json', validation)
    assert all(sha(p) == h for p,h in sources.items())
    assert binding == {name: sha(args.initial/name) for name in binding}
    assert not list(root.rglob('*0143*'))
    io.save(args.output/'completion.json', {'finished_unix_ns': time.time_ns(), 'sources_unchanged': True,
        'initial_fit_unchanged': True, 'selected_arm': chosen, 'validation_assets_loaded': validation is not None,
        'validation_gate_passed': validation is not None and validation['conditional_reconstruction_gate_passed'],
        'evaluation_assets_loaded': False, 'scientific_acceptance': False, 'wall_seconds': time.monotonic()-started})


if __name__ == '__main__':
    main()
