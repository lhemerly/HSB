#!/usr/bin/env python3
"""Audit a frozen coronary fit and diagnose errors without opening evaluation."""
import argparse
import copy
import json
from pathlib import Path
import time

import numpy as np
import torch

from prepare_coronary_reference import sha
import train_coronary_boundary as pipeline
from audit_coronary_regions import regional_metrics


def read(path):
    return json.loads(path.read_text())


def metrics(prediction, case, norm):
    actual = case['truth'][case['frames']]
    difference = prediction - actual
    w = case['weights'][None, :, None]
    velocity_error = float(np.mean(np.sum(w * difference[:, :, :3] ** 2, axis=(1, 2))))
    velocity_reference = float(np.mean(np.sum(w * actual[:, :, :3] ** 2, axis=(1, 2))))
    pressure_error = float(np.mean(np.sum(w[:, :, 0] * difference[:, :, 3] ** 2, axis=1)))
    pressure_reference = float(np.mean(np.sum(w[:, :, 0] *
        (actual[:, :, 3] - case['p_ref'][case['frames'], None]) ** 2, axis=1)))
    return {'normalized_mse': (velocity_error / norm['velocity_scale'] ** 2 +
                               pressure_error / norm['pressure_scale'] ** 2) / 4,
            'velocity_relative_l2': (velocity_error / velocity_reference) ** .5,
            'velocity_component_rmse_declared_m_s': (velocity_error / 3) ** .5,
            'pressure_rmse_declared_pa': pressure_error ** .5,
            'pressure_difference_relative_l2': (pressure_error / pressure_reference) ** .5}


def equal_metrics(expected, actual):
    assert expected.keys() == actual.keys()
    for name in expected:
        np.testing.assert_allclose(expected[name], actual[name], rtol=3e-14, atol=1e-14)


def rotated_case(item, root, rotation, translation, port_features=None):
    case = pipeline.load_case(item, root)
    case['positions'] = case['positions'] @ rotation.T + translation
    case['truth'][:, :, :3] = case['truth'][:, :, :3] @ rotation.T
    g = case['geometry']
    g['port_centroids_source'] = g['port_centroids_source'] @ rotation.T + translation / .01
    g['port_normals'] = g['port_normals'] @ rotation.T
    pipeline.geometric_frame(case, root, 'inlet_outlet', False)
    with np.load(root / 'directions' / (item['case'] + '.npz'), allow_pickle=False) as values:
        case['directions'] = np.concatenate([
            values[key] @ rotation.T @ case['basis']
            for key in ['inlet_distance_gradient_direction', 'nearest_wall_direction']], axis=1)
    if port_features is not None:
        with np.load(port_features / (item['case'] + '.npz'), allow_pickle=False) as values:
            case['port_directions'] = values['port_distance_gradient_direction'] @ rotation.T @ case['basis']
    return case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fit', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    start = time.monotonic()
    assert (args.fit / 'selection.json').is_file(), 'only audit a finished frozen fit'
    assert not args.output.exists(), 'audit output must be new'
    torch.set_num_threads(4)
    torch.use_deterministic_algorithms(True)
    config = read(args.fit / 'training-config.json')
    selection = read(args.fit / 'selection.json')
    norm = read(args.fit / 'normalization.json')
    history = read(args.fit / 'progress.json')
    manifest_path = Path(config['settings']['manifest'])
    pipeline.MANIFEST = manifest_path
    manifest = read(manifest_path)
    root = Path(manifest['output_root'])
    port_features = None if config.get('port_features') is None else Path(config['port_features'])
    assert sha(manifest_path) == config['manifest_sha256']
    assert sha(Path(pipeline.__file__)) == sha(args.fit / 'train_script.py') == config['script_sha256']
    for name, digest in config['dependencies_sha256'].items():
        assert sha(Path('scripts') / name) == digest
    for name, key in [('model.json', 'model_sha256'), ('normalization.json', 'normalization_sha256'),
                      ('training-config.json', 'config_sha256'),
                      ('validation-reference/evaluation.json', 'report_sha256')]:
        assert sha(args.fit / name) == selection[key]
    admission = root / 'native/validation.json'
    assert sha(admission) == config['native_admission_sha256']
    assert config['native_admission_before_training']
    assert config['native_admission_mtime_unix_ns'] <= config['training_started_unix_ns'] < selection['created_unix_ns']
    assert not config['evaluation_assets_loaded'] and not selection['evaluation_assets_loaded']
    context = norm.get('boundary_context', {'mode': 'send_only'})
    assert context == config.get('boundary_context', {'mode': 'send_only'})
    assert context['mode'] == config['settings'].get('boundary_context', 'send_only')
    if context['mode'] == 'local_return':
        assert context['return_neighbors'] == config['settings']['return_neighbors']
    assert not list(root.rglob('*0143*'))
    assert config['coordinate_frame'] == 'inlet_outlet' and config['geometry_directions']
    items = [x for x in manifest['cases'] if x['split'] != 'evaluation_reserved']
    cases = [pipeline.load_case(x, root) for x in items]
    for case in cases:
        pipeline.geometric_frame(case, root, config['coordinate_frame'], config['geometry_directions'], port_features)
        assert case['source_sha256'] == config['source_sha256'][case['case']]
    training = [c for c in cases if c['split'] == 'train']
    validation = next(c for c in cases if c['split'] == 'validation')
    assert [c['case'] for c in training] == config['training_cases'] == norm['fit_cases']
    assert validation['case'] == config['validation_case'] == '0141_H_CORO_KD'
    assert config['reserved_evaluation'] == '0143_H_CORO_KD'
    region_directory = None if config.get('regions') is None else Path(config['regions'])
    if region_directory is not None:
        binding = pipeline.regional.attach(cases, region_directory, manifest_path, sha(admission))
        assert binding == config['regional_inputs']
        for name, expected in config['regional_objective_sha256'].items():
            assert sha(args.fit / name) == expected
        fitted = read(args.fit / 'regional-objective.json')
        saved_weights = np.load(args.fit / 'loss-weights.npz', allow_pickle=False)
        assert saved_weights.files == [c['case'] for c in training]
        assert [row['case'] for row in fitted] == [c['case'] for c in training]
        for case, row in zip(training, fitted, strict=True):
            assert row['training_only'] and row['frames'] == case['frames']
            assert row['global_fraction'] == .5 and row['scale_floor_fraction'] == .1
            target = case['truth'][case['frames']]
            expected = np.repeat((case['weights'] * .5)[:, None], 4, axis=1)
            for region, statistics in zip(case['regions'], row['regions'], strict=True):
                assert statistics['name'] == region['name'] and statistics['selection_sha256'] == region['selection_sha256']
                w = region['weights'][None, :]
                v2 = float(np.mean(np.sum(np.sum(target[:, :, :3]**2, axis=2)*w, axis=1))/3)
                p2 = float(np.mean(np.sum((target[:, :, 3]-case['p_ref'][case['frames'], None])**2*w, axis=1)))
                scales = np.sqrt([v2, p2])
                np.testing.assert_allclose(scales, [statistics['velocity_component_rms'], statistics['pressure_difference_rms']], rtol=2e-14)
                scales = np.maximum(scales, .1*np.array([norm['velocity_scale'], norm['pressure_scale']]))
                np.testing.assert_allclose(scales, statistics['effective_scales'], rtol=2e-14)
                ratio = (np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])/scales[[0, 0, 0, 1]])**2
                expected += .5/len(case['regions'])*region['weights'][:, None]*ratio
            np.testing.assert_allclose(saved_weights[case['case']], expected.astype(np.float32), rtol=2e-7, atol=1e-12)

    # Recompute scale fits explicitly; validation never enters these reductions.
    v, p = [], []
    for case in training:
        assert norm['fit_frames'][case['case']] == case['frames']
        actual = case['truth'][case['frames']]
        w = case['weights'][None, :, None]
        v.append(np.mean(np.sum(actual[:, :, :3] ** 2 * w, axis=1)))
        p.append(np.mean(np.sum((actual[:, :, 3] - case['p_base'][case['frames']]) ** 2 * w[:, :, 0], axis=1)))
    scales = {'velocity_scale': float(np.sqrt(np.mean(v))),
              'pressure_scale': float(np.sqrt(np.mean(p))),
              'position_scale': float(np.mean([np.max(np.max(c['positions'], axis=0) - np.min(c['positions'], axis=0)) for c in training])),
              'source_dt_scale': float(np.mean([c['geometry']['source_step_interval'] for c in training]))}
    for name, expected in scales.items():
        np.testing.assert_allclose(norm[name], expected, rtol=2e-14, atol=0)
    expected_steps = [0] + [x for x in range(1, config['settings']['steps'] + 1)
                           if x % config['settings']['validate_every'] == 0 or x == config['settings']['steps']]
    assert [r['step'] for r in history] == expected_steps
    def recorded_score(report):
        if region_directory is None:
            return report['model']['normalized_mse']
        regional_score = np.mean([(3*r['model']['velocity_relative_l2']**2+
                                   r['model']['pressure_difference_relative_l2']**2)/4
                                  for r in report['regional_validation']])
        value = .5*report['model']['normalized_mse']+.5*regional_score
        np.testing.assert_allclose(report['regional_selection_score'], value, rtol=2e-14, atol=0)
        return report['regional_selection_score']
    chosen = min(history, key=lambda r: recorded_score(r['validation']))
    assert chosen['step'] == selection['selected_step']
    assert recorded_score(chosen['validation']) == selection['selection_score']
    assert selection['trained_weights_selected'] == (selection['selected_step'] > 0)

    original = read(args.fit / 'model.json')
    assert original['edge_names'] == ['mesh_and_boundary']
    model = pipeline.load_model_record(original)
    assert model.export() == original
    report = read(args.fit / 'validation-reference/evaluation.json')
    arrays = np.load(args.fit / 'validation-reference/predictions.npz', allow_pickle=False)
    diagnostics = []
    for case in cases:
        case['graph'] = pipeline.graph(case, norm)
        # Independently enumerate geometry-nearest return edges, without using
        # the context helper's sort or descriptor construction.
        g = case['graph']; n = g['n']; ports = g['ports']
        returned = set()
        if context['mode'] == 'local_return':
            for port in range(ports):
                ids = sorted(range(n), key=lambda i: (case['geometry']['port_distance_source'][i, port], i))
                returned.update((i, n+port) for i in ids[:context['return_neighbors']])
        expected_edges = set(map(tuple, case['geometry']['mesh_edges']))
        expected_edges.update((n+p, i) for p in range(ports) for i in range(n))
        expected_edges.update(returned)
        np.testing.assert_array_equal(g['edges'], sorted(expected_edges))
        assert np.bincount(g['edges'][:, 1], minlength=n+ports).max() <= 1024
        for row, (a, b) in enumerate(g['edges']):
            if (a, b) not in returned or 'port_directions' not in case:
                continue
            p = b-n
            np.testing.assert_array_equal(g['attributes'][row, 4:].numpy(), np.array([
                case['geometry']['port_distance_source'][a, p]*.01/norm['position_scale'],
                *case['port_directions'][a, p]], dtype=np.float32))
        prediction = pipeline.predict(model, case, norm)
        observed = metrics(prediction, case, norm)
        # Optimistic label-dependent diagnostic: unavoidable error if velocity
        # were restricted to the geometry's mesh-distance gradient direction.
        truth = case['truth'][case['frames']]
        tangent = case['directions'][:, :3]
        projected = np.sum(truth[:, :, :3] * tangent, axis=2)[:, :, None] * tangent
        w = case['weights'][None, :, None]
        floor = np.sqrt(np.sum((projected - truth[:, :, :3]) ** 2 * w) /
                        np.sum(truth[:, :, :3] ** 2 * w))
        diagnostics.append({'case': case['case'], 'role': case['split'], 'model': observed,
                            'label_dependent_direction_projection_error': float(floor),
                            'projection_is_inference_baseline': False})
        if case['split'] == 'validation':
            np.testing.assert_array_equal(arrays['prediction'], prediction)
            np.testing.assert_array_equal(arrays['truth'], truth)
            np.testing.assert_array_equal(arrays['truth_source_frame'], case['source_truth'][case['frames']])
            np.testing.assert_array_equal(arrays['prediction_source_frame'][:, :, :3], prediction[:, :, :3] @ case['basis'].T)
            equal_metrics(report['model'], observed)
            for name, reference in report['baselines'].items():
                equal_metrics(reference, metrics(arrays[name], case, norm))
            reversed_case = case | {'frames': list(reversed(case['frames']))}
            np.testing.assert_array_equal(pipeline.predict(model, reversed_case, norm)[::-1], prediction)
            unlabeled = case.copy(); unlabeled.pop('truth'); unlabeled.pop('source_truth')
            np.testing.assert_array_equal(pipeline.predict(model, unlabeled, norm), prediction)
        print(json.dumps(diagnostics[-1]), flush=True)

    expected_gates = {
        'beats_all_baselines': all(report['model'][key] < min(b[key] for b in report['baselines'].values())
                                  for key in ['velocity_relative_l2', 'pressure_rmse_declared_pa']),
        'velocity_relative_l2_below_0_2': report['model']['velocity_relative_l2'] < .2,
        'pressure_difference_relative_l2_below_0_3': report['model']['pressure_difference_relative_l2'] < .3}
    assert expected_gates == report['validation_gates']
    expected_acceptance = all(expected_gates.values())
    regional_gates = None
    if region_directory is not None:
        regional_gates = []
        for region, saved in zip(validation['regions'], report['regional_validation'], strict=True):
            assert region['name'] == saved['name'] and region['selection_sha256'] == saved['selection_sha256']
            values = {'model': arrays['prediction']} | {name: arrays[name] for name in report['baselines']}
            checked = {}
            for name, prediction in values.items():
                m = regional_metrics(prediction, arrays['truth'], validation['p_ref'][validation['frames']], region['weights'])
                assert m is not None and m['velocity_relative_l2'] is not None and m['pressure_difference_relative_l2'] is not None
                expected = {k: m[k] for k in ['velocity_relative_l2', 'pressure_rmse_declared_pa', 'pressure_difference_relative_l2']}
                expected['relative_field_error'] = (3*m['velocity_relative_l2']**2+m['pressure_difference_relative_l2']**2)/4
                equal_metrics(saved['model'] if name == 'model' else saved['baselines'][name], expected)
                checked[name] = expected
            gates = {'velocity_relative_l2_below_0_2': checked['model']['velocity_relative_l2'] < .2,
                     'pressure_difference_relative_l2_below_0_3': checked['model']['pressure_difference_relative_l2'] < .3,
                     'beats_all_baselines': all(checked['model'][key] < min(m[key] for name, m in checked.items() if name != 'model')
                        for key in ['velocity_relative_l2', 'pressure_rmse_declared_pa'])}
            assert gates == saved['gates']; regional_gates.append(gates)
        assert report['global_conditional_reconstruction_gate_passed'] == expected_acceptance
        assert report['regional_gate_passed'] == all(all(g.values()) for g in regional_gates)
        expected_acceptance &= report['regional_gate_passed']
    assert expected_acceptance == report['conditional_reconstruction_gate_passed'] == selection['conditional_reconstruction_gate_passed']
    assert recorded_score(report) == selection['selection_score']

    # Rotation/translation of source coordinates must preserve canonical inputs.
    rotation, _ = np.linalg.qr(np.array([[.3, -.7, .9], [.8, .2, -.4], [.1, .6, .5]]))
    if np.linalg.det(rotation) < 0:
        rotation[:, 2] *= -1
    item = next(x for x in items if x['split'] == 'validation')
    changed = rotated_case(item, root, rotation, np.array([.137, -.221, .089]), port_features)
    changed['graph'] = pipeline.graph(changed, norm)
    np.testing.assert_array_equal(changed['graph']['edges'], validation['graph']['edges'])
    transformed = pipeline.predict(model, changed, norm)
    expected = arrays['prediction']
    normalized_difference = (transformed - expected) / np.array(
        [norm['velocity_scale']] * 3 + [norm['pressure_scale']])
    maximum = float(np.max(np.abs(normalized_difference)))
    assert maximum < 2e-4, maximum
    gauge_error = None
    if norm.get('pressure_gauge_mode') == 'time_dependent_offset_invariant':
        gauge = 1000 * np.sin(2 * np.pi * np.arange(len(validation['truth'])) / len(validation['truth']))
        shifted = copy.deepcopy(validation)
        shifted['outlet_pressure'] += gauge[:, None]
        shifted['p_ref'] += gauge
        shifted['p_base'] += gauge[:, None]
        shifted_prediction = pipeline.predict(model, shifted, norm)
        shifted_prediction[:, :, 3] -= gauge[validation['frames'], None]
        difference = (shifted_prediction - arrays['prediction']) / np.array(
            [norm['velocity_scale']] * 3 + [norm['pressure_scale']])
        gauge_error = float(np.max(np.abs(difference)))
        assert gauge_error < 2e-4, gauge_error
    args.output.mkdir()
    value = {'schema': 'hemo-admitted-coronary-fit-audit-v1', 'passed': True,
             'script_sha256': sha(__file__), 'fit_path': str(args.fit),
             'selection_sha256': sha(args.fit / 'selection.json'), 'selected_step': selection['selected_step'],
             'model_sha256': selection['model_sha256'], 'normalization_training_only': True,
             'port_features': None if port_features is None else str(port_features),
             'boundary_context': context, 'context_edges_independently_verified': True,
             'native_admission_before_training': True, 'query_order_exact': True,
             'inference_without_field_labels_exact': True,
             'rigid_motion_maximum_normalized_difference': maximum,
             'pressure_gauge_mode': norm.get('pressure_gauge_mode', 'legacy_reference_differences'),
             'time_dependent_pressure_gauge_maximum_normalized_difference': gauge_error,
             'independent_metrics': diagnostics, 'validation_gates': expected_gates,
             'regional_weights_training_only_verified': region_directory is not None,
             'regional_validation_gates': regional_gates,
             'conditional_reconstruction_gate_passed': expected_acceptance,
             'evaluation_assets_loaded': False, 'physical_units_verified': False,
             'timestamps_verified': False, 'independent_patient_accuracy': False,
             'scientific_acceptance': False, 'full_system_complete': False,
             'wall_seconds': time.monotonic() - start}
    (args.output / 'audit.json').write_text(json.dumps(value, indent=2) + '\n')
    print(json.dumps(value), flush=True)


if __name__ == '__main__':
    main()
