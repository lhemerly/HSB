#!/usr/bin/env python3
"""Report frozen model errors on publisher-selected coronary regions.

This is a diagnostic of the existing train/validation samples, not a new test
set, anatomical-label certification or a replacement for global quality gates.
"""
import argparse
import json
from pathlib import Path
import shutil
import time

import numpy as np
import torch

from prepare_coronary_reference import sha
import train_coronary_boundary as pipeline


def read(path):
    return json.loads(path.read_text())


def regional_metrics(prediction, truth, reference_pressure, weights):
    assert prediction.shape == truth.shape and truth.ndim == 3 and truth.shape[2] == 4
    assert weights.shape == truth.shape[1:2] and reference_pressure.shape == truth.shape[:1]
    assert np.isfinite(prediction).all() and np.isfinite(truth).all()
    assert np.isfinite(reference_pressure).all() and np.isfinite(weights).all() and np.all(weights >= 0)
    if weights.sum() == 0:
        return None
    w = weights / weights.sum()
    difference = prediction - truth
    v_error = float(np.mean(np.sum(difference[:, :, :3] ** 2 * w[None, :, None], axis=(1, 2))))
    v_signal = float(np.mean(np.sum(truth[:, :, :3] ** 2 * w[None, :, None], axis=(1, 2))))
    p_error = float(np.mean(np.sum(difference[:, :, 3] ** 2 * w[None, :], axis=1)))
    p_signal = float(np.mean(np.sum((truth[:, :, 3] - reference_pressure[:, None]) ** 2 * w[None, :], axis=1)))
    return {'velocity_relative_l2': None if v_signal == 0 else (v_error / v_signal) ** .5,
            'velocity_component_rmse_declared_m_s': (v_error / 3) ** .5,
            'reference_velocity_vector_rms_declared_m_s': v_signal ** .5,
            'pressure_rmse_declared_pa': p_error ** .5,
            'pressure_difference_relative_l2': None if p_signal == 0 else (p_error / p_signal) ** .5,
            'reference_pressure_difference_rms_declared_pa': p_signal ** .5}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--fit', type=Path, required=True)
    parser.add_argument('--regions', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    started = time.monotonic()
    assert not args.output.exists()
    config = read(args.fit / 'training-config.json')
    selection = read(args.fit / 'selection.json')
    normalizer = read(args.fit / 'normalization.json')
    for filename, key in [('model.json', 'model_sha256'), ('normalization.json', 'normalization_sha256'),
                          ('training-config.json', 'config_sha256'),
                          ('validation-reference/evaluation.json', 'report_sha256')]:
        assert sha(args.fit / filename) == selection[key]
    assert sha(args.fit / 'train_script.py') == config['script_sha256']
    assert not config['evaluation_assets_loaded'] and not selection['evaluation_assets_loaded']
    pipeline.MANIFEST = Path(config['settings']['manifest'])
    assert sha(pipeline.MANIFEST) == config['manifest_sha256']
    manifest = read(pipeline.MANIFEST)
    root = Path(manifest['output_root'])
    regions = read(args.regions / 'preparation.json')
    assert regions['manifest_sha256'] == config['manifest_sha256']
    assert sha(root / 'native/validation.json') == regions['native_admission_sha256'] == config['native_admission_sha256']
    assert regions['script_sha256'] == sha(Path(__file__).with_name('prepare_coronary_regions.py'))
    assert not regions['target_arrays_loaded'] and not regions['boundary_traces_loaded'] and not regions['evaluation_assets_loaded']
    assert not list(root.rglob('*0143*'))
    items = [c for c in manifest['cases'] if c['split'] != 'evaluation_reserved']
    assert [r['case'] for r in regions['cases']] == [c['case'] for c in items]
    args.output.mkdir(parents=True)
    shutil.copyfile(__file__, args.output / 'audit_script.py')
    torch.set_num_threads(4)
    torch.use_deterministic_algorithms(True)
    model = pipeline.load_model_record(read(args.fit / 'model.json'))
    port_features = None if config.get('port_features') is None else Path(config['port_features'])
    records = []
    for item, region_case in zip(items, regions['cases'], strict=True):
        for path, expected in region_case['input_sha256'].items():
            assert sha(path) == expected
        case = pipeline.load_case(item, root)
        pipeline.geometric_frame(case, root, config['coordinate_frame'], config['geometry_directions'], port_features)
        assert case['source_sha256'] == config['source_sha256'][case['case']]
        case['graph'] = pipeline.graph(case, normalizer)
        prediction = pipeline.predict(model, case, normalizer)
        truth = case['truth'][case['frames']]
        if case['split'] == 'validation':
            with np.load(args.fit / 'validation-reference/predictions.npz', allow_pickle=False) as original:
                np.testing.assert_array_equal(prediction, original['prediction'])
                np.testing.assert_array_equal(truth, original['truth'])
        filename = args.output / (case['case'] + '.npz')
        np.savez_compressed(filename, prediction=prediction, truth=truth,
                            source_pressure_reference=case['p_ref'][case['frames']],
                            volume_node_ids=case['geometry']['volume_node_ids'], basis=case['basis'])
        rows = []
        for region in region_case['regions']:
            directory = Path(region['directory'])
            assert sha(directory / 'selection.npz') == region['selection_sha256']
            with np.load(directory / 'selection.npz', allow_pickle=False) as a:
                np.testing.assert_array_equal(a['sampled_node_indices'], case['geometry']['volume_node_ids'])
                weights = a['sampled_nodal_volume_source_cubed']
            count = int(np.count_nonzero(weights))
            assert count == region['sampled_nodes_with_positive_weight']
            values = regional_metrics(prediction, truth, case['p_ref'][case['frames']], weights)
            row = {'source_label': region['source_label'], 'sampled_nodes': count,
                   'region_parent_volume_fraction': region['region_parent_volume_fraction'],
                   'fraction_of_global_training_nodal_weight_at_region_nodes': float(case['weights'][weights > 0].sum()),
                   'metrics': values, 'selection_sha256': region['selection_sha256']}
            rows.append(row)
            print(json.dumps({'case': case['case'], 'split': case['split'], **row}), flush=True)
        records.append({'case': case['case'], 'split': case['split'], 'regions': rows,
                        'global_metrics': pipeline.metrics(prediction, case, normalizer),
                        'prediction_file': str(filename), 'prediction_sha256': sha(filename)})
    pipeline.save(args.output / 'audit.json', {'schema': 'hemo-coronary-regional-audit-v1',
        'cases': records, 'fit': str(args.fit), 'selection_sha256': sha(args.fit / 'selection.json'),
        'model_sha256': sha(args.fit / 'model.json'), 'regions_sha256': sha(args.regions / 'preparation.json'),
        'script_sha256': sha(__file__), 'replay_pipeline_sha256': sha(pipeline.__file__),
        'original_training_pipeline_sha256': config['script_sha256'],
        'validation_replay_exact': True, 'evaluation_assets_loaded': False,
        'sampled_regions_only': True, 'new_acceptance_gate': False,
        'global_quality_gate_passed': selection['conditional_reconstruction_gate_passed'],
        'regions_may_overlap': True, 'anatomical_labels_independently_verified': False,
        'physical_units_verified': False, 'scientific_acceptance': False,
        'wall_seconds': time.monotonic() - started})


if __name__ == '__main__':
    main()
