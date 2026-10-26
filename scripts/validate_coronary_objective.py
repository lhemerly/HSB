#!/usr/bin/env python3
"""Independent objective/gradient checks, gate guards and frozen-fit replay."""
import argparse
import ast
import copy
import json
from pathlib import Path
import shutil

import numpy as np
import torch

import coronary_region_objective as regional
import train_coronary_boundary as pipeline
from prepare_coronary_reference import sha


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(__file__, args.output / 'validate_script.py')
    torch.set_num_threads(4)
    torch.use_deterministic_algorithms(True)
    checks = []

    def rejects(name, operation):
        try:
            operation()
        except AssertionError:
            checks.append(name)
        else:
            raise AssertionError('accepted invalid objective: ' + name)

    truth = np.arange(3*5*4, dtype=float).reshape(3, 5, 4)/4 + 1
    case = {'case': 'analytic', 'split': 'train', 'truth': truth, 'frames': [1, 2],
            'p_ref': np.array([1., 2., 3.]), 'weights': np.array([1., 2., 3., 4., 5.])/15,
            'regions': [{'name': 'small', 'weights': np.array([0., .25, .75, 0., 0.]), 'selection_sha256': 'fixture-a'},
                        {'name': 'overlapping', 'weights': np.array([0., 0., .3, .7, 0.]), 'selection_sha256': 'fixture-b'}]}
    norm = {'velocity_scale': 2., 'pressure_scale': 5.}
    weights, fitted = regional.training_weights(case, norm)
    delta = torch.tensor(np.arange(20).reshape(5, 4)/31-.2, dtype=torch.float64, requires_grad=True)
    observed = torch.sum(delta.square()*torch.from_numpy(weights))/4
    # Independently form the actual global + per-region dimensional objectives.
    expected = .5*torch.sum(delta.square()*torch.tensor(case['weights'][:, None]))/4
    for region in case['regions']:
        w = region['weights']
        v2 = sum(w[n]*truth[t, n, c]**2 for t in [1, 2] for n in range(5) for c in range(3))/6
        p2 = sum(w[n]*(truth[t, n, 3]-case['p_ref'][t])**2 for t in [1, 2] for n in range(5))/2
        scales = [max(v2**.5, .2)]*3+[max(p2**.5, .5)]
        dimensional_error = delta*torch.tensor([2., 2., 2., 5.])
        expected += .25*torch.sum((dimensional_error/torch.tensor(scales)).square()*torch.tensor(w[:, None]))/4
    np.testing.assert_allclose(observed.detach(), expected.detach(), rtol=5e-8)
    gradient_a, = torch.autograd.grad(observed, delta, retain_graph=True)
    gradient_b, = torch.autograd.grad(expected, delta)
    np.testing.assert_allclose(gradient_a, gradient_b, rtol=8e-8, atol=1e-14)
    checks += ['independent_dimensional_loss', 'independent_loss_gradient']
    assert np.all(weights >= .5*case['weights'][:, None] - 1e-8)
    checks.append('original_global_loss_retained')
    shifted = copy.deepcopy(case)
    offset = np.array([100., -200., 300.])
    shifted['truth'][:, :, 3] += offset[:, None]; shifted['p_ref'] += offset
    changed, changed_fitted = regional.training_weights(shifted, norm)
    np.testing.assert_array_equal(changed, weights); assert changed_fitted == fitted
    checks.append('training_pressure_gauge_invariance')
    rotated = copy.deepcopy(case)
    rotation, _ = np.linalg.qr(np.array([[.2, .4, .1], [-.3, .2, .5], [.7, -.4, .2]]))
    rotated['truth'][:, :, :3] = rotated['truth'][:, :, :3] @ rotation
    np.testing.assert_allclose(regional.training_weights(rotated, norm)[0], weights, rtol=1e-7)
    checks.append('training_rotation_invariance')
    for role in ['validation', 'evaluation_reserved']:
        rejects(role + '_cannot_fit_objective', lambda role=role: regional.training_weights({'split': role}, norm))
    zero = copy.deepcopy(case); zero['truth'][:] = 0; zero['p_ref'][:] = 0
    zero_weights, zero_fit = regional.training_weights(zero, norm)
    assert np.isfinite(zero_weights).all()
    assert all(s['effective_scales'] == [.2, .5] for s in zero_fit['regions'])
    checks.append('training_zero_signal_uses_declared_floor')
    bad = copy.deepcopy(case); bad['regions'][0]['weights'][0] = -.1
    rejects('negative_training_region_weight', lambda: regional.training_weights(bad, norm))
    bad = copy.deepcopy(case); bad['truth'][1, 0, 0] = np.nan
    rejects('nonfinite_training_target', lambda: regional.training_weights(bad, norm))

    validation = case | {'split': 'validation'}
    actual = truth[case['frames']]
    baseline = {'zero': np.zeros_like(actual)}
    global_pass = {'model': {'normalized_mse': 0.}, 'conditional_reconstruction_gate_passed': True}
    report = regional.augment_report(copy.deepcopy(global_pass), actual, validation, baseline)
    assert report['conditional_reconstruction_gate_passed'] and report['regional_gate_passed']
    assert regional.selection_score(report) == 0
    checks.append('exact_solution_passes_global_and_region_gates')
    report = regional.augment_report(copy.deepcopy(global_pass), actual*3, validation, baseline)
    assert report['global_conditional_reconstruction_gate_passed'] and not report['conditional_reconstruction_gate_passed']
    checks.append('regional_failure_cannot_pass_global_only')
    report = regional.augment_report({'model': {'normalized_mse': 1.}, 'conditional_reconstruction_gate_passed': False}, actual, validation, baseline)
    assert report['regional_gate_passed'] and not report['conditional_reconstruction_gate_passed']
    checks.append('global_failure_cannot_pass_regional_only')
    assert regional.selection_score({'model': {'normalized_mse': 7.}}) == 7.
    checks.append('legacy_selection_score_unchanged')
    rejects('zero_validation_signal_is_not_a_false_pass', lambda: regional.metrics(actual, zero, zero['regions'][0]['weights']))

    # Verify both pressure layouts and the earlier four-edge layout unchanged.
    historical = [Path('data/coronary-boundary-admitted-validation/fit'),
                  Path('data/coronary-boundary-model-validation/port-fit'),
                  Path('data/coronary-boundary-model-validation/gauge-invariant-fit'),
                  Path('data/coronary-region-objective-validation/fit')]
    current = {n.name: ast.dump(n) for n in ast.parse(Path(pipeline.__file__).read_text()).body
               if isinstance(n, (ast.FunctionDef, ast.ClassDef))}
    previous = {n.name: ast.dump(n) for n in ast.parse((historical[-1]/'train_script.py').read_text()).body
                if isinstance(n, (ast.FunctionDef, ast.ClassDef))}
    for name in ['Model', 'load_model_record', 'load_case', 'normalizer', 'geometric_frame',
                 'features', 'predict', 'metrics', 'baselines', 'export_reference']:
        assert current[name] == previous[name], name
    checks.append('model_features_prediction_and_normalization_functions_unchanged')
    replays = []
    for fit in historical:
        config = json.loads((fit/'training-config.json').read_text())
        pipeline.MANIFEST = Path(config['settings']['manifest'])
        assert sha(pipeline.MANIFEST) == config['manifest_sha256']
        manifest = json.loads(pipeline.MANIFEST.read_text()); root = Path(manifest['output_root'])
        item = next(c for c in manifest['cases'] if c['split'] == 'validation')
        case = pipeline.load_case(item, root)
        ports = None if config.get('port_features') is None else Path(config['port_features'])
        pipeline.geometric_frame(case, root, config['coordinate_frame'], config['geometry_directions'], ports)
        normalizer = json.loads((fit/'normalization.json').read_text())
        model = pipeline.load_model_record(json.loads((fit/'model.json').read_text()))
        case['graph'] = pipeline.graph(case, normalizer)
        predicted = pipeline.predict(model, case, normalizer)
        with np.load(fit/'validation-reference/predictions.npz', allow_pickle=False) as saved:
            np.testing.assert_array_equal(predicted, saved['prediction'])
        # Even malformed/empty regional metadata cannot become a field input.
        case['regions'] = [{'name': 'poison', 'weights': np.full(len(case['positions']), np.nan)}]
        np.testing.assert_array_equal(pipeline.predict(model, case, normalizer), predicted)
        replays.append({'fit': str(fit), 'model_sha256': sha(fit/'model.json'),
                        'all_validation_frames_exact': len(predicted), 'regions_not_inference_inputs': True})
    pipeline.save(args.output/'validation.json', {'passed': True, 'checks': checks, 'historical_replays': replays,
        'source_sha256': {str(Path('scripts')/p): sha(Path('scripts')/p) for p in
            ['coronary_region_objective.py', 'coronary_context_graph.py', 'train_coronary_boundary.py', 'audit_coronary_fit.py', 'validate_coronary_objective.py']},
        'evaluation_assets_loaded': False})
    print(json.dumps({'passed': True, 'checks': len(checks), 'exact_historical_frames': sum(r['all_validation_frames_exact'] for r in replays)}))


if __name__ == '__main__':
    main()
