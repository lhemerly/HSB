#!/usr/bin/env python3
"""Train full trajectories through geometry-conditioned response kernels.

Training-only selection is frozen before optional validation. Existing absolute
global AND regional thresholds must pass on training cases before validation
field assets are opened. Reserved evaluation is never acquired by this script.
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
import torch

import coronary_response_operator as response
import diagnose_coronary_representation as diagnostic
import train_coronary_boundary as pipeline
from prepare_coronary_reference import sha

SEED = 20261026
SOURCE_FIT = Path('data/coronary-region-objective-validation/fit')


def setup(source_fit=SOURCE_FIT):
    config = diagnostic.read(source_fit/'training-config.json')
    selection = diagnostic.read(source_fit/'selection.json')
    assert sha(source_fit/'training-config.json') == selection['config_sha256']
    pipeline.MANIFEST = Path(config['settings']['manifest'])
    manifest = diagnostic.read(pipeline.MANIFEST)
    assert sha(pipeline.MANIFEST) == config['manifest_sha256']
    root = Path(manifest['output_root'])
    admission = diagnostic.read(root/'native/validation.json')
    assert admission['passed'] and sha(root/'native/validation.json') == config['native_admission_sha256']
    assert sha('target/release/examples/coronary_boundary_reference') == admission['binary_sha256']
    assert not list(root.rglob('*0143*'))
    return config, manifest, root


def load_case(item, root, config):
    assert item['split'] in ('train', 'validation')
    case = pipeline.load_case(item, root)
    pipeline.geometric_frame(case, root, 'inlet_outlet', True, Path(config['port_features']))
    assert case['source_sha256'] == config['source_sha256'][case['case']]
    return case


def attach_training(cases, config, norm):
    weights = {}
    for case in cases:
        diagnostic.training_regions(case, config)
        weight, _ = pipeline.regional.training_weights(case, norm)
        case['loss_weight'] = torch.from_numpy(weight)
        weights[case['case']] = weight
        target = case['truth'][case['frames']].copy()
        target[:, :, 3] -= case['p_base'][case['frames']]
        target /= [norm['velocity_scale']]*3+[norm['pressure_scale']]
        case['target'] = torch.from_numpy(target.astype(np.float32))
        case['response_graph'] = response.prepare_graph(case, norm)
        case['response_conditions'] = response.conditions(case, norm)
    return weights


def assess_training(model, cases, norm, output, step):
    rows = []; arrays = {}; losses = []
    for case in cases:
        prediction = response.predict(model, case, norm)
        metrics = diagnostic.field_metrics(prediction, case, norm, {r['name']: r['weights'] for r in case['regions']})
        arrays[case['case']] = prediction
        # Select using the same normalized, fixed weighted training objective.
        error = (prediction-case['truth'][case['frames']])/np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
        loss = float(np.mean(np.sum(error**2*case['loss_weight'].numpy()[None], axis=(1, 2)))/4)
        losses.append(loss)
        absolute = lambda m: m['velocity_relative_l2'] < .2 and m['pressure_difference_relative_l2'] < .3
        gates = {'global': absolute(metrics['global']),
                 'regions': {name: absolute(value) for name, value in metrics['regions'].items()}}
        rows.append({'case': case['case'], 'metrics': metrics, 'loss': loss, 'gates': gates,
                     'training_gate_passed': gates['global'] and all(gates['regions'].values())})
    path = output/f'prediction-{step:04}.npz'
    np.savez_compressed(path, **arrays)
    return {'step': step, 'cases': rows, 'training_score': float(np.mean(losses)),
            'training_gate_passed': all(r['training_gate_passed'] for r in rows),
            'predictions_sha256': sha(path)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--steps', type=int, default=3000)
    parser.add_argument('--report-every', type=int, default=500)
    parser.add_argument('--source-fit', type=Path, default=SOURCE_FIT)
    args = parser.parse_args()
    assert 1 <= args.steps <= 6000 and 1 <= args.report_every <= args.steps
    args.output.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    torch.set_num_threads(4); torch.manual_seed(SEED); torch.use_deterministic_algorithms(True)
    config, manifest, root = setup(args.source_fit)
    sources = {str(Path('scripts')/name): sha(Path('scripts')/name) for name in
               ['train_coronary_response.py', 'coronary_response_operator.py', 'validate_coronary_response.py',
                'diagnose_coronary_representation.py', 'validate_coronary_representation.py',
                'train_coronary_boundary.py']+pipeline.DEPENDENCIES}
    frozen = args.output/'sources'; frozen.mkdir()
    for p in sources:
        shutil.copyfile(p, frozen/Path(p).name)
    items = [item for item in manifest['cases'] if item['split'] == 'train']
    contract = {'schema': 'hemo-coronary-response-training-v1', 'created_unix_ns': time.time_ns(),
                'source_fit': str(args.source_fit), 'source_config_sha256': sha(args.source_fit/'training-config.json'),
                'native_admission_sha256': sha(root/'native/validation.json'),
                'source_sha256': sources, 'steps': args.steps, 'report_every': args.report_every, 'seed': SEED,
                'cases': [item['case'] for item in items], 'hidden': 64, 'processors': 4,
                'initialization': 'random geometry encoder; zero final response decoder layers; no pretrained coefficients loaded',
                'objective': 'equal cases, full trajectories, half global and half regional training-only normalized weights',
                'selection': 'minimum training objective over reports including zero baseline',
                'validation_policy': 'one frozen candidate only if every global and regional training velocity <0.2 and pressure-difference <0.3; unchanged validation gates afterward',
                'reserved_evaluation': '0143_H_CORO_KD', 'evaluation_assets_loaded': False,
                'python': platform.python_version(), 'torch': torch.__version__, 'numpy': np.__version__,
                'physical_units_verified': False, 'timestamps_verified': False, 'scientific_acceptance': False}
    diagnostic.save(args.output/'contract.json', contract)
    training = [load_case(item, root, config) for item in items]
    norm = pipeline.normalizer(training)
    weights = attach_training(training, config, norm)
    diagnostic.save(args.output/'normalization.json', norm)
    np.savez_compressed(args.output/'loss-weights.npz', **weights)
    model = response.ResponseModel(); model.zero_response()
    optimizer = torch.optim.Adam(model.parameters(), lr=.001)
    rng = np.random.default_rng(SEED); schedule = []
    while len(schedule) < args.steps:
        schedule.extend(rng.permutation(len(training)).tolist())
    schedule = schedule[:args.steps]
    history = [assess_training(model, training, norm, args.output, 0)]
    best = copy.deepcopy(model.state_dict()); chosen = history[0]
    print(json.dumps({'event': 'initial', 'parameters': sum(p.numel() for p in model.parameters()),
                      'training_score': chosen['training_score']}), flush=True)
    for step, index in enumerate(schedule, 1):
        case = training[index]; model.train(); optimizer.zero_grad(set_to_none=True)
        pred = model(case['response_graph'], *case['response_conditions'])
        loss = ((pred-case['target']).square()*case['loss_weight'][None]).sum(dim=(1, 2)).mean()/4
        assert torch.isfinite(loss)
        loss.backward(); torch.nn.utils.clip_grad_norm_(model.parameters(), 1., error_if_nonfinite=True)
        optimizer.step()
        for group in optimizer.param_groups:
            group['lr'] = .001*(.1+.9*.5*(1+math.cos(math.pi*step/args.steps)))
        if step % args.report_every == 0 or step == args.steps:
            row = assess_training(model, training, norm, args.output, step)
            row['wall_seconds'] = time.monotonic()-start
            history.append(row)
            if row['training_score'] < chosen['training_score']:
                best = copy.deepcopy(model.state_dict()); chosen = row
            (args.output/'progress.json').write_text(json.dumps(history, indent=2, allow_nan=False)+'\n')
            print(json.dumps({'event': 'progress', 'step': step, 'score': row['training_score'],
                 'training_gate_passed': row['training_gate_passed'], 'cases': [{
                 'case': r['case'], 'velocity': r['metrics']['global']['velocity_relative_l2'],
                 'worst_regional_velocity': max(m['velocity_relative_l2'] for m in r['metrics']['regions'].values())}
                 for r in row['cases']], 'seconds': row['wall_seconds']}), flush=True)
    model.load_state_dict(best); record = model.export()
    diagnostic.save(args.output/'model.json', record)
    selected = {'selected_step': chosen['step'], 'training_score': chosen['training_score'],
                'training_gate_passed': chosen['training_gate_passed'], 'created_unix_ns': time.time_ns(),
                'model_sha256': sha(args.output/'model.json'), 'normalization_sha256': sha(args.output/'normalization.json'),
                'contract_sha256': sha(args.output/'contract.json'), 'validation_assets_loaded': False,
                'evaluation_assets_loaded': False, 'scientific_acceptance': False}
    diagnostic.save(args.output/'selection.json', selected)
    restored = response.load_model(record)
    with np.load(args.output/f"prediction-{chosen['step']:04}.npz", allow_pickle=False) as predictions:
        for case in training:
            np.testing.assert_array_equal(response.predict(restored, case, norm), predictions[case['case']])
    validation_report = None
    if chosen['training_gate_passed'] and chosen['step'] > 0:
        item = next(x for x in manifest['cases'] if x['split'] == 'validation')
        validation = load_case(item, root, config)
        pipeline.regional.attach(training+[validation], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        validation['response_graph'] = response.prepare_graph(validation, norm)
        prediction = response.predict(model, validation, norm)
        baseline, _ = pipeline.baselines(validation, training, norm)
        validation_report = pipeline.assess(prediction, validation, norm, baseline)
        np.savez_compressed(args.output/'validation-predictions.npz', prediction=prediction, **baseline)
        diagnostic.save(args.output/'validation.json', validation_report)
    assert all(sha(p) == h for p, h in sources.items()), 'source changed during training'
    assert not list(root.rglob('*0143*'))
    diagnostic.save(args.output/'completion.json', {'finished_unix_ns': time.time_ns(),
        'selected_step': chosen['step'], 'case_schedule': schedule, 'sources_unchanged': True,
        'validation_assets_loaded': validation_report is not None,
        'validation_gate_passed': validation_report is not None and validation_report['conditional_reconstruction_gate_passed'],
        'evaluation_assets_loaded': False, 'scientific_acceptance': False,
        'parameters': sum(p.numel() for p in model.parameters()), 'wall_seconds': time.monotonic()-start})


if __name__ == '__main__':
    main()
