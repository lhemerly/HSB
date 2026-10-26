#!/usr/bin/env python3
"""Checkpoint checks for public coronary preparation, not trained-model acceptance."""
import argparse
import copy
import json
from pathlib import Path
import subprocess

import numpy as np
import torch

from prepare_coronary_reference import VtkReference, sha
import train_coronary_boundary as training


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(4)
    manifest_path = Path('scripts/coronary-boundary-admitted-assets.json')
    manifest = json.loads(manifest_path.read_text())
    root = Path(manifest['output_root'])
    training.MANIFEST = manifest_path
    checks = []
    inputs = {}

    def pin(path):
        inputs[str(path)] = sha(path)

    # The decoder's default contract must still reproduce the frozen 0140 data.
    frozen = Path('data/vtu-reference-validation/reference')
    decoder = VtkReference((frozen / 'result.vtu').read_bytes())
    p, t, nodes, elements = decoder.geometry()
    with np.load(frozen / 'mesh.npz', allow_pickle=False) as mesh:
        for name, actual in [('positions', p), ('cells', t),
                             ('global_node_ids', nodes), ('global_element_ids', elements)]:
            np.testing.assert_array_equal(actual, mesh[name])
            checks.append('decoder default exact ' + name)
    with np.load(frozen / 'fields.npz', allow_pickle=False) as fields:
        for name in fields.files:
            np.testing.assert_array_equal(decoder.array('PointData', name), fields[name])
            checks.append('decoder default exact ' + name)
    for name in ['result.vtu', 'mesh.npz', 'fields.npz']:
        pin(frozen / name)
    for kwargs in [dict(maximum_input_bytes=1), dict(maximum_decoded_bytes=1),
                   dict(maximum_input_bytes=1_000_000_001), dict(maximum_decoded_bytes=2_000_000_001)]:
        try:
            VtkReference((frozen / 'result.vtu').read_bytes(), **kwargs).geometry()
        except AssertionError:
            checks.append('decoder rejects ' + str(kwargs))
        else:
            raise AssertionError(kwargs)

    admitted = json.loads((root / 'native/validation.json').read_text())
    assert admitted['passed'] and admitted['checks'] == 2116
    assert admitted['binary_sha256'] == sha('target/release/examples/coronary_boundary_reference')
    pin(root / 'native/validation.json')
    cases = [training.load_case(item, root) for item in manifest['cases']
             if item['split'] != 'evaluation_reserved']
    for case in cases:
        training.geometric_frame(case, root, 'inlet_outlet', True)
        original = case['source_truth'][:, :, :3]
        np.testing.assert_allclose(case['truth'][:, :, :3] @ case['basis'].T,
                                   original, rtol=1e-12, atol=1e-12)
        np.testing.assert_array_equal(case['truth'][:, :, 3], case['source_truth'][:, :, 3])
        checks.append(case['case'] + ' canonical velocity roundtrip and pressure identity')
        for name in ['preparation.json', 'geometry.npz', 'conditions.npz', 'targets.npz']:
            pin(root / 'prepared' / case['case'] / name)
        pin(root / 'directions' / (case['case'] + '.npz'))
        pin(root / 'directions' / (case['case'] + '.json'))
    fit_cases = [c for c in cases if c['split'] == 'train']
    norm = training.normalizer(fit_cases)
    try:
        training.normalizer(cases)
    except AssertionError:
        checks.append('normalizer rejects validation case')
    else:
        raise AssertionError('validation normalization accepted')
    for case in cases:
        graph = training.graph(case, norm)
        assert graph['static'].shape[1] == 21
        frame = case['frames'][0]
        before = training.features(case, graph, frame, norm).numpy().copy()
        assert before.shape == (2048 + graph['ports'], 30) and np.isfinite(before).all()
        no_labels = copy.deepcopy(case)
        no_labels.pop('truth'); no_labels.pop('source_truth')
        other_graph = training.graph(no_labels, norm)
        np.testing.assert_array_equal(graph['edges'], other_graph['edges'])
        np.testing.assert_array_equal(before, training.features(no_labels, other_graph, frame, norm))
        checks.append(case['case'] + ' inference features work without interior or initial labels')
        shifted = copy.deepcopy(no_labels)
        for key in ['outlet_pressure', 'p_ref', 'p_base']:
            shifted[key] = shifted[key] + 8192.
        np.testing.assert_allclose(before, training.features(shifted, graph, frame, norm),
                                   rtol=0, atol=1e-6)
        checks.append(case['case'] + ' constant pressure offset leaves normalized features unchanged')
        assert np.all(graph['edges'][:, 1] < graph['n'])
        checks.append(case['case'] + ' boundary anchors receive no interior messages')

    # Recompute the rejected pilot's metrics with explicit weighted NumPy sums.
    pilot = Path('data/coronary-boundary-validation/fit')
    report = json.loads((pilot / 'validation-reference/evaluation.json').read_text())
    prep = Path('data/coronary-boundary-validation/prepared/0141_H_CORO_KD')
    with np.load(prep / 'geometry.npz', allow_pickle=False) as g:
        weights = g['nodal_volume_source_cubed'].copy()
        outlet_areas = g['port_area_source_squared'][~g['port_is_inlet']]
    weights /= weights.sum()
    with np.load(prep / 'conditions.npz', allow_pickle=False) as c:
        reference_pressure = np.average(c['outlet_pressure_source'] * .1, axis=1, weights=outlet_areas)[2:]
    with np.load(pilot / 'validation-reference/predictions.npz', allow_pickle=False) as a:
        truth = a['truth']; error = a['prediction'] - truth
    velocity_error = np.mean(np.sum(error[:, :, :3] ** 2 * weights[None, :, None], axis=(1, 2)))
    velocity_reference = np.mean(np.sum(truth[:, :, :3] ** 2 * weights[None, :, None], axis=(1, 2)))
    pressure_error = np.mean(np.sum(error[:, :, 3] ** 2 * weights, axis=1))
    pressure_reference = np.mean(np.sum((truth[:, :, 3] - reference_pressure[:, None]) ** 2 * weights, axis=1))
    independent = {'velocity_relative_l2': float(np.sqrt(velocity_error / velocity_reference)),
                   'velocity_component_rmse_declared_m_s': float(np.sqrt(velocity_error / 3)),
                   'pressure_rmse_declared_pa': float(np.sqrt(pressure_error)),
                   'pressure_difference_relative_l2': float(np.sqrt(pressure_error / pressure_reference))}
    for key, value in independent.items():
        np.testing.assert_allclose(value, report['model'][key], rtol=2e-14, atol=0)
        checks.append('independent rejected-pilot metric ' + key)
    assert not report['conditional_reconstruction_gate_passed']
    for path in [pilot / 'validation-reference/evaluation.json', pilot / 'validation-reference/predictions.npz',
                 prep / 'geometry.npz', prep / 'conditions.npz']:
        pin(path)

    # Early validation and overwrite guards must not create result directories.
    request = json.loads((root / 'native/0140_H_CORO_KD-request.json').read_text())
    binary = 'target/release/examples/coronary_boundary_reference'
    invalid = []
    for name, edit in [('unknown-field', lambda r: r.update(extra=True)),
                       ('zero-scale', lambda r: r.update(velocity_to_m_s=0)),
                       ('duplicate-interior', lambda r: r['interior_nodes'].__setitem__(1, r['interior_nodes'][0])),
                       ('duplicate-snapshot', lambda r: r['snapshots'].__setitem__(1, r['snapshots'][0]))]:
        value = copy.deepcopy(request); edit(value)
        path = args.output / (name + '.json'); path.write_text(json.dumps(value))
        destination = args.output / (name + '-result')
        invalid.append((name, [binary, 'does-not-exist.vtu', str(path), str(destination)], destination))
    invalid.append(('existing-output', [binary, 'does-not-exist.vtu', str(root / 'native/0140_H_CORO_KD-request.json'), str(args.output)], None))
    invalid.append(('existing-admission', [binary, 'admit', 'does-not-exist.vtu', '.01', str(args.output)], None))
    for name, command, destination in invalid:
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
        (args.output / (name + '.log')).write_bytes(result.stdout)
        assert result.returncode != 0 and b'No such file' not in result.stdout, name
        if destination is not None:
            assert not destination.exists()
        checks.append('native guard ' + name)
    assert not list(root.rglob('*0143*'))
    assert not (root / 'fit').exists()
    checks.append('reserved coronary evaluation absent and revised fit not run')
    pin(manifest_path)
    value = {'schema': 'hemo-coronary-boundary-checkpoint-audit-v1', 'passed': True,
             'checks': checks, 'check_count': len(checks), 'input_sha256': inputs,
             'script_sha256': sha(__file__), 'native_comparisons': admitted['checks'],
             'rejected_pilot_independent_metrics': independent,
             'revised_fit_run': False, 'evaluation_assets_loaded': False,
             'physical_units_verified': False, 'timestamps_verified': False,
             'scientific_acceptance': False, 'full_system_complete': False}
    (args.output / 'audit.json').write_text(json.dumps(value, indent=2) + '\n')
    print(json.dumps({k: v for k, v in value.items() if k not in ['checks', 'input_sha256']}))


if __name__ == '__main__':
    main()
