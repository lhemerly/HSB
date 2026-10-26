#!/usr/bin/env python3
"""Fixed response-model continuation with an input-only temporal loss metric."""
import argparse
import json
import math
from pathlib import Path
import platform
import shutil
import time

import numpy as np
import torch

import coronary_temporal_objective as temporal
import coronary_regional_weights as regional
import coronary_response_operator as response
import diagnose_coronary_representation as io
import finetune_coronary_regions as prior
import train_coronary_boundary as pipeline
import train_coronary_response as base
from prepare_coronary_reference import sha

CONTROL = Path('data/coronary-weighting-validation/fit')
ADDED = ['coronary_temporal_objective.py', 'train_coronary_temporal.py', 'validate_coronary_temporal.py']


def control_binding():
    contract = io.read(CONTROL/'contract.json'); selection = io.read(CONTROL/'selection.json')
    assert sha(CONTROL/'contract.json') == selection['contract_sha256']
    assert sha(CONTROL/'normalization.json') == selection['normalization_sha256']
    assert sha(CONTROL/'control/model.json') == selection['endpoints']['control']['model_sha256']
    assert contract['initial'] == str(prior.INITIAL) and contract['arms']['control'] == .1
    assert contract['steps_per_arm'] == 2000 and contract['initial_learning_rate'] == .0003
    assert contract['seed'] == prior.SEED and io.read(CONTROL/'completion.json')['sources_unchanged']
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(CONTROL/'sources'/Path(path).name)
    binding = {name: sha(CONTROL/name) for name in ['contract.json', 'selection.json', 'completion.json',
               'normalization.json', 'control/model.json', 'control/progress.json', 'control/loss-weights.npz']}
    return contract, selection, binding


def assess(model, cases, norm, directory, step):
    report = base.assess_training(model, cases, norm, directory, step)
    values = []
    with np.load(directory/f'prediction-{step:04}.npz', allow_pickle=False) as predictions:
        for case, row in zip(cases, report['cases'], strict=True):
            error = (predictions[case['case']]-case['truth'][case['frames']])/np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
            value = float(temporal.loss(torch.from_numpy(error), case['loss_weight'].double(), case['temporal'].double()))
            row['temporal_loss'] = value; values.append(value)
    report['temporal_score'] = float(np.mean(values))
    report['absolute_gate'] = regional.absolute_gate(report['cases'])
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--steps', type=int, default=2000)
    parser.add_argument('--report-every', type=int, default=100)
    parser.add_argument('--condition-limit', type=float, default=100.)
    args = parser.parse_args()
    assert 1 <= args.steps <= 2000 and 1 <= args.report_every <= args.steps
    assert np.isfinite(args.condition_limit) and 1 <= args.condition_limit <= 10000
    args.output.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(4); torch.manual_seed(prior.SEED); torch.use_deterministic_algorithms(True)
    started = time.monotonic()
    old, control, binding = control_binding()
    sources = dict(old['sources_sha256'])
    for name in ADDED: sources['scripts/'+name] = sha('scripts/'+name)
    frozen = args.output/'sources'; frozen.mkdir()
    for path in sources: shutil.copyfile(path, frozen/Path(path).name)
    contract = {'schema': 'hemo-coronary-temporal-continuation-v1', 'created_unix_ns': time.time_ns(),
        'initial': old['initial'], 'initial_sha256': old['initial_sha256'], 'control': str(CONTROL),
        'control_sha256': binding, 'sources_sha256': sources, 'steps': args.steps,
        'report_every': args.report_every, 'condition_limit': args.condition_limit, 'seed': prior.SEED,
        'optimizer': 'fresh Adam; same defaults as frozen control', 'initial_learning_rate': .0003,
        'scheduler': 'cosine to one tenth', 'gradient_clip': 1.,
        'control_comparison': 'existing frozen control, not a new independent run; matched full comparison only at 2000 updates',
        'objective': 'same original spatial weights; input-only symmetric bounded temporal precision with mean eigenvalue one',
        'selection': 'fixed endpoint; existing absolute training gates must pass before one validation call',
        'python': platform.python_version(), 'numpy': np.__version__, 'torch': torch.__version__,
        'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
        'physical_units_verified': False, 'timestamps_verified': False, 'scientific_acceptance': False}
    io.save(args.output/'contract.json', contract)
    _, initial_selection, initial_binding, config, manifest, root, cases, norm = prior.prepare(prior.INITIAL)
    assert initial_binding == contract['initial_sha256']
    io.save(args.output/'normalization.json', norm)
    arrays = {}; statistics = []
    with np.load(CONTROL/'control/loss-weights.npz') as weights:
        for case in cases:
            np.testing.assert_array_equal(case['loss_weight'], weights[case['case']])
            a, row = temporal.fit(*(x.numpy() for x in case['response_conditions']), case['split'], args.condition_limit)
            case['temporal'] = torch.from_numpy(a); arrays[case['case']] = a
            statistics.append({'case': case['case'], **row})
    np.savez_compressed(args.output/'temporal-transforms.npz', **arrays)
    io.save(args.output/'temporal-statistics.json', statistics)
    model = response.load_model(io.read(prior.INITIAL/'model.json'))
    optimizer = torch.optim.Adam(model.parameters(), lr=.0003)
    schedule = control['case_schedule'][:args.steps]
    history = [assess(model, cases, norm, args.output, 0)]
    with np.load(args.output/'prediction-0000.npz') as current, np.load(prior.INITIAL/f"prediction-{initial_selection['selected_step']:04}.npz") as before:
        for case in cases: np.testing.assert_array_equal(current[case['case']], before[case['case']])
    for step, index in enumerate(schedule, 1):
        case = cases[index]; model.train(); optimizer.zero_grad(set_to_none=True)
        pred = model(case['response_graph'], *case['response_conditions'])
        loss = temporal.loss(pred-case['target'], case['loss_weight'], case['temporal'])
        assert torch.isfinite(loss)
        loss.backward(); torch.nn.utils.clip_grad_norm_(model.parameters(), 1., error_if_nonfinite=True)
        optimizer.step()
        for group in optimizer.param_groups:
            group['lr'] = .0003*(.1+.9*.5*(1+math.cos(math.pi*step/args.steps)))
        if step % args.report_every == 0 or step == args.steps:
            row = assess(model, cases, norm, args.output, step)
            row['wall_seconds'] = time.monotonic()-started; history.append(row)
            (args.output/'progress.json').write_text(json.dumps(history, indent=2, allow_nan=False)+'\n')
            print(json.dumps({'step': step, 'temporal_score': row['temporal_score'], 'original_score': row['training_score'],
                'gate': row['absolute_gate'], 'global_velocity': [c['metrics']['global']['velocity_relative_l2'] for c in row['cases']],
                'wall_seconds': row['wall_seconds']}), flush=True)
    io.save(args.output/'model.json', model.export())
    restored = response.load_model(io.read(args.output/'model.json'))
    with np.load(args.output/f'prediction-{args.steps:04}.npz') as final:
        for case in cases: np.testing.assert_array_equal(response.predict(restored, case, norm), final[case['case']])
    chosen = history[-1]
    io.save(args.output/'selection.json', {'created_unix_ns': time.time_ns(), 'selected_step': args.steps,
        'model_sha256': sha(args.output/'model.json'), 'normalization_sha256': sha(args.output/'normalization.json'),
        'contract_sha256': sha(args.output/'contract.json'), 'report': chosen, 'case_schedule': schedule,
        'control_comparison_matched': args.steps == old['steps_per_arm'],
        'validation_assets_loaded': False, 'evaluation_assets_loaded': False, 'scientific_acceptance': False})
    validation = None
    if chosen['absolute_gate']['passed']:
        case = base.load_case(next(x for x in manifest['cases'] if x['split'] == 'validation'), root, config)
        pipeline.regional.attach(cases+[case], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        case['response_graph'] = response.prepare_graph(case, norm)
        prediction = response.predict(model, case, norm); baselines, _ = pipeline.baselines(case, cases, norm)
        validation = pipeline.assess(prediction, case, norm, baselines)
        np.savez_compressed(args.output/'validation-predictions.npz', prediction=prediction, **baselines)
        io.save(args.output/'validation.json', validation)
    assert sources == {p: sha(p) for p in sources}
    assert binding == control_binding()[2] and initial_binding == prior.initial_binding(prior.INITIAL)[2]
    assert not list(root.rglob('*0143*'))
    io.save(args.output/'completion.json', {'finished_unix_ns': time.time_ns(), 'sources_unchanged': True,
        'control_and_initial_unchanged': True, 'validation_assets_loaded': validation is not None,
        'validation_gate_passed': validation is not None and validation['conditional_reconstruction_gate_passed'],
        'evaluation_assets_loaded': False, 'scientific_acceptance': False, 'wall_seconds': time.monotonic()-started})


if __name__ == '__main__': main()
