#!/usr/bin/env python3
"""Isolated regional training objective and validation criteria.

Region selections affect training loss and evaluation only, never model inputs.
Training denominators use training frames only. Validation relative errors are
metrics on validation labels, not fitted inference normalization statistics.
"""
import json
from pathlib import Path

import numpy as np

from prepare_coronary_reference import sha

GLOBAL_FRACTION = .5
SCALE_FLOOR_FRACTION = .1


def attach(cases, directory, manifest, admission_sha256):
    path = directory / 'preparation.json'
    record = json.loads(path.read_text())
    assert record['manifest_sha256'] == sha(manifest)
    assert record['native_admission_sha256'] == admission_sha256
    assert record['script_sha256'] == sha(Path(__file__).with_name('prepare_coronary_regions.py'))
    assert not record['target_arrays_loaded'] and not record['boundary_traces_loaded'] and not record['evaluation_assets_loaded']
    assert [r['case'] for r in record['cases']] == [c['case'] for c in cases]
    bound = {}
    for case, row in zip(cases, record['cases'], strict=True):
        assert case['split'] == row['split'] and case['split'] in ['train', 'validation']
        assert 1 <= len(row['regions']) <= 16
        for name, expected in row['input_sha256'].items():
            assert sha(name) == expected
        labels = [r['source_label'] for r in row['regions']]
        assert len(labels) == len(set(labels))
        regions = []
        for region in row['regions']:
            source = Path(region['directory']) / 'selection.npz'
            assert sha(source) == region['selection_sha256']
            with np.load(source, allow_pickle=False) as a:
                np.testing.assert_array_equal(a['sampled_node_indices'], case['geometry']['volume_node_ids'])
                weights = a['sampled_nodal_volume_source_cubed']
            assert weights.shape == (len(case['positions']),) and np.isfinite(weights).all()
            assert np.all(weights >= 0) and np.isfinite(weights.sum()) and weights.sum() > 0
            assert np.count_nonzero(weights) == region['sampled_nodes_with_positive_weight']
            regions.append({'name': region['source_label'], 'weights': weights / weights.sum(),
                            'selection_sha256': region['selection_sha256']})
        case['regions'] = regions
        bound[case['case']] = {r['name']: r['selection_sha256'] for r in regions}
    return {'preparation_sha256': sha(path), 'selections_sha256': bound,
            'inference_inputs_changed': False, 'source_labels_independently_verified': False}


def training_weights(case, norm):
    assert case['split'] == 'train', 'validation/evaluation cannot fit training weights'
    truth = case['truth'][case['frames']]
    assert truth.shape == (len(case['frames']), len(case['weights']), 4)
    assert np.isfinite(truth).all() and len(case['regions']) > 0
    global_weights = case['weights']
    assert np.isfinite(global_weights).all() and np.all(global_weights >= 0)
    np.testing.assert_allclose(global_weights.sum(), 1., rtol=0, atol=1e-12)
    result = np.repeat((GLOBAL_FRACTION * global_weights)[:, None], 4, axis=1)
    stats = []
    for region in case['regions']:
        w = region['weights']
        assert w.shape == global_weights.shape and np.isfinite(w).all() and np.all(w >= 0)
        np.testing.assert_allclose(w.sum(), 1., rtol=0, atol=1e-12)
        v2 = float(np.mean(np.einsum('tnc,n->tc', truth[:, :, :3]**2, w)))
        p2 = float(np.mean(np.einsum('tn,n->t',
            (truth[:, :, 3] - case['p_ref'][case['frames'], None])**2, w)))
        scales = np.maximum(np.sqrt([v2, p2]), SCALE_FLOOR_FRACTION *
                            np.array([norm['velocity_scale'], norm['pressure_scale']]))
        assert np.isfinite(scales).all() and np.all(scales > 0)
        multipliers = (np.array([norm['velocity_scale'], norm['pressure_scale']]) / scales)**2
        result += ((1 - GLOBAL_FRACTION) / len(case['regions'])) * w[:, None] * multipliers[[0, 0, 0, 1]]
        stats.append({'name': region['name'], 'velocity_component_rms': v2**.5,
                      'pressure_difference_rms': p2**.5, 'effective_scales': scales.tolist(),
                      'selection_sha256': region['selection_sha256']})
    assert np.isfinite(result).all() and np.all(result >= 0)
    return result.astype(np.float32), {'case': case['case'], 'frames': case['frames'], 'regions': stats,
        'global_fraction': GLOBAL_FRACTION, 'scale_floor_fraction': SCALE_FLOOR_FRACTION,
        'training_only': True, 'regions_may_overlap': True,
        'loss_definition': 'sum over nodes and four normalized channels of weighted squared error / 4; half original global loss, half equal-region relative-field loss with training-only RMS denominators'}


def metrics(prediction, case, weights):
    truth = case['truth'][case['frames']]
    assert prediction.shape == truth.shape and weights.shape == truth.shape[1:2]
    assert np.isfinite(prediction).all() and np.isfinite(truth).all()
    assert np.isfinite(weights).all() and np.all(weights >= 0)
    np.testing.assert_allclose(weights.sum(), 1., rtol=0, atol=1e-12)
    error = prediction - truth
    v_error = float(np.mean(np.einsum('tnc,n->t', error[:, :, :3]**2, weights)))
    v_signal = float(np.mean(np.einsum('tnc,n->t', truth[:, :, :3]**2, weights)))
    p_error = float(np.mean(np.einsum('tn,n->t', error[:, :, 3]**2, weights)))
    p_signal = float(np.mean(np.einsum('tn,n->t',
        (truth[:, :, 3] - case['p_ref'][case['frames'], None])**2, weights)))
    assert np.isfinite([v_error, v_signal, p_error, p_signal]).all() and v_signal > 0 and p_signal > 0
    return {'velocity_relative_l2': (v_error/v_signal)**.5,
            'pressure_rmse_declared_pa': p_error**.5,
            'pressure_difference_relative_l2': (p_error/p_signal)**.5,
            'relative_field_error': (3*v_error/v_signal+p_error/p_signal)/4}


def augment_report(report, prediction, case, baselines):
    assert case['split'] == 'validation' and case['regions']
    rows = []
    for region in case['regions']:
        model = metrics(prediction, case, region['weights'])
        references = {name: metrics(value, case, region['weights']) for name, value in baselines.items()}
        gates = {'velocity_relative_l2_below_0_2': model['velocity_relative_l2'] < .2,
                 'pressure_difference_relative_l2_below_0_3': model['pressure_difference_relative_l2'] < .3,
                 'beats_all_baselines': all(model[k] < min(r[k] for r in references.values())
                     for k in ['velocity_relative_l2', 'pressure_rmse_declared_pa'])}
        rows.append({'name': region['name'], 'model': model, 'baselines': references, 'gates': gates,
                     'selection_sha256': region['selection_sha256']})
    report['regional_validation'] = rows
    report['global_conditional_reconstruction_gate_passed'] = report['conditional_reconstruction_gate_passed']
    report['regional_gate_passed'] = all(all(r['gates'].values()) for r in rows)
    report['conditional_reconstruction_gate_passed'] &= report['regional_gate_passed']
    report['regional_selection_score'] = (GLOBAL_FRACTION * report['model']['normalized_mse'] +
        (1 - GLOBAL_FRACTION) * float(np.mean([r['model']['relative_field_error'] for r in rows])))
    report['regional_selection_definition'] = 'half global normalized MSE plus half mean regional (3 velocity relative L2 squared + pressure-difference relative L2 squared) / 4; validation labels define error metrics only'
    return report


def selection_score(report):
    return report.get('regional_selection_score', report['model']['normalized_mse'])
