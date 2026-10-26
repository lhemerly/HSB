#!/usr/bin/env python3
"""Check rigid-flow pressure-offset invariance and exact historical replay."""
import argparse
import copy
import json
from pathlib import Path
import shutil

import numpy as np
import torch

import train_coronary_boundary as pipeline
from prepare_coronary_reference import sha


def read(path):
    return json.loads(path.read_text())


def bind(item, root, ports):
    case = pipeline.load_case(item, root)
    pipeline.geometric_frame(case, root, 'inlet_outlet', True, ports)
    return case


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(__file__, args.output / 'validate_script.py')
    torch.set_num_threads(4)
    torch.manual_seed(20261026)
    torch.use_deterministic_algorithms(True)
    manifest_path = Path('scripts/coronary-boundary-admitted-assets.json')
    manifest = read(manifest_path); root = Path(manifest['output_root'])
    ports = Path('data/coronary-boundary-model-validation/port-features')
    pipeline.MANIFEST = manifest_path
    items = [x for x in manifest['cases'] if x['split'] != 'evaluation_reserved']
    cases = [bind(item, root, ports) for item in items]
    norm = pipeline.normalizer([c for c in cases if c['split'] == 'train'])
    assert norm['pressure_gauge_mode'] == 'time_dependent_offset_invariant'
    model = pipeline.Model(32, 2, 28, 8)
    assert pipeline.load_model_record(model.export()).export() == model.export()
    (args.output / 'untrained-fixture-model.json').write_text(json.dumps(model.export(), separators=(',', ':')) + '\n')
    rows = []
    for case in cases:
        case['graph'] = pipeline.graph(case, norm)
        graph = case['graph']; count = len(case['truth'])
        baseline = pipeline.predict(model, case, norm)
        original_features = [pipeline.features(case, graph, i, norm).numpy() for i in case['frames']]
        assert all(x.shape[1] == 28 for x in original_features)
        for name, gauge in [
            ('constant', np.full(count, 1000.)),
            ('sinusoidal', 1000 * np.sin(np.arange(count) * 2 * np.pi / count)),
            ('nonperiodic', np.linspace(-1200, 1300, count) + 500 * (-1.) ** np.arange(count))]:
            changed = copy.deepcopy(case)
            changed['outlet_pressure'] += gauge[:, None]
            # Reconstruct the reference and baseline from the changed supplied
            # pressures, rather than assuming they shift correctly.
            changed['p_ref'] = np.average(changed['outlet_pressure'], axis=1,
                                           weights=changed['area'][changed['outlets']])
            distance = changed['geometry']['port_distance_source'][:, changed['outlets']]
            weights = (distance.min(axis=1, keepdims=True) / distance) ** 2
            weights /= weights.sum(axis=1, keepdims=True)
            changed['p_base'] = changed['outlet_pressure'] @ weights.T
            feature_error = 0.
            for i, expected in zip(case['frames'], original_features, strict=True):
                actual = pipeline.features(changed, graph, i, norm).numpy()
                feature_error = max(feature_error, float(np.max(np.abs(actual - expected))))
                np.testing.assert_allclose(actual, expected, rtol=0, atol=2e-6)
            actual = pipeline.predict(model, changed, norm)
            actual[:, :, 3] -= gauge[case['frames'], None]
            scaled_difference = (actual - baseline) / np.array(
                [norm['velocity_scale']] * 3 + [norm['pressure_scale']])
            error = float(np.max(np.abs(scaled_difference)))
            assert error < 2e-5, (case['case'], name, error)
            rows.append({'case': case['case'], 'offset': name, 'frames': len(case['frames']),
                         'maximum_feature_difference': feature_error,
                         'maximum_normalized_output_difference': error})
        invalid = norm | {'pressure_gauge_mode': 'unsupported'}
        try:
            pipeline.features(case, graph, case['frames'][0], invalid)
        except AssertionError:
            pass
        else:
            raise AssertionError('unknown pressure feature contract accepted')
        unlabeled = case.copy(); unlabeled.pop('truth'); unlabeled.pop('source_truth')
        np.testing.assert_array_equal(pipeline.predict(model, unlabeled, norm), baseline)

    # The new default must not silently reinterpret previously exported weights.
    historical = []
    item = next(x for x in items if x['split'] == 'validation')
    for fit in [root / 'fit', Path('data/coronary-boundary-model-validation/port-fit')]:
        config = read(fit / 'training-config.json')
        old_norm = read(fit / 'normalization.json')
        assert 'pressure_gauge_mode' not in old_norm
        old_ports = None if config.get('port_features') is None else Path(config['port_features'])
        case = bind(item, root, old_ports); case['graph'] = pipeline.graph(case, old_norm)
        loaded = pipeline.load_model_record(read(fit / 'model.json'))
        prediction = pipeline.predict(loaded, case, old_norm)
        with np.load(fit / 'validation-reference/predictions.npz', allow_pickle=False) as original:
            np.testing.assert_array_equal(prediction, original['prediction'])
        historical.append({'fit': str(fit), 'model_sha256': sha(fit / 'model.json'),
                           'all_18_frames_exact': True, 'contract': 'legacy_reference_differences'})
    assert not list(root.rglob('*0143*'))
    result = {'schema': 'hemo-coronary-conditioning-validation-v1', 'passed': True,
              'scope': 'rigid incompressible conditioning and frozen research replay; no trained-model accuracy claim',
              'script_sha256': sha(__file__), 'trainer_sha256': sha(pipeline.__file__),
              'manifest_sha256': sha(manifest_path), 'model_fixture_trained': False,
              'new_node_features': 28, 'edge_features': 8,
              'pressure_gauge_mode': norm['pressure_gauge_mode'], 'comparisons': rows,
              'case_offset_combinations': len(rows), 'total_frame_comparisons': sum(r['frames'] for r in rows),
              'unknown_contract_rejections': len(cases), 'label_free_inference_checks': len(cases),
              'historical_replays': historical, 'evaluation_assets_loaded': False,
              'physical_units_verified': False, 'scientific_acceptance': False, 'full_system_complete': False}
    (args.output / 'validation.json').write_text(json.dumps(result, indent=2) + '\n')
    print(json.dumps({k: v for k, v in result.items() if k != 'comparisons'}))


if __name__ == '__main__':
    main()
