#!/usr/bin/env python3
"""Verify training cohort bindings, split guards and unchanged loss semantics."""
import argparse
import copy
import json
from pathlib import Path
import tempfile

import numpy as np
import torch

import coronary_case_data as data
import coronary_training_cohort as cohort
import train_coronary_response as training


def audit(root, output):
    record = json.loads((root/'preparation.json').read_text())
    for p, digest in record['source_sha256'].items(): assert data.sha(p) == digest
    for name, digest in record['output_sha256'].items(): assert data.sha(root/name) == digest
    seen = []; original_load = np.load

    def guarded_load(path, *args, **kwargs):
        path = str(path); seen.append(path)
        assert '0141_H_CORO_KD' not in path and '0143_H_CORO_KD' not in path and 'stable_5' not in path
        return original_load(path, *args, **kwargs)

    np.load = guarded_load
    try: cases, norm = cohort.load_cohort(root/'cohort.json')
    finally: np.load = original_load
    assert [c['case'] for c in cases] == record['case_order']
    assert norm == json.loads((root/'normalization.json').read_text())
    assert norm == json.loads(Path('data/healthy-case-validation/audit/normalization.json').read_text())
    stats = cohort.attach_training(cases, norm)
    assert stats == json.loads((root/'loss-weight-statistics.json').read_text())
    checks = ['source_and_output_hashes', 'only_four_training_cases_loaded',
              'normalization_matches_independently_assembled_cohort', 'loss_statistics_exact_replay']
    baseline = json.loads((root/'zero-response-baseline.json').read_text())
    assert not baseline['training_gate_passed'] and len(baseline['cases']) == 4
    with np.load(root/'prediction-0000.npz', allow_pickle=False) as predictions:
        for case, row in zip(cases, baseline['cases'], strict=True):
            value = predictions[case['case']]
            assert np.all(value[:, :, :3] == 0)
            np.testing.assert_array_equal(value[:, :, 3], case['p_base'][case['frames']])
            assert row['case'] == case['case'] and not row['training_gate_passed']
            assert len(row['gates']['regions']) == len(case['regions'])
            for region in case['regions']:
                assert not row['gates']['regions'][region['name']]
            # Independent f64 contraction of normalized target and fixed weights.
            expected_loss = float(np.mean(np.sum(case['target'].numpy().astype(float)**2*
                                                  case['loss_weight'].numpy()[None], axis=(1, 2)))/4)
            np.testing.assert_allclose(expected_loss, row['loss'], rtol=2e-7, atol=1e-8)
    checks.append('all_36_regional_and_four_global_zero_baseline_gates_remain_closed')
    original_case_load, original_healthy_load = training.load_case, data.load_case
    contract = json.loads((root/'cohort.json').read_text())

    def forbidden(*args, **kwargs):
        raise AssertionError('target loading occurred before contract rejection')

    mutations = [('validation_case', lambda x: x['legacy_cases'].__setitem__(0, '0141_H_CORO_KD')),
                 ('reserved_case', lambda x: x['legacy_cases'].__setitem__(0, '0143_H_CORO_KD')),
                 ('duplicate_case', lambda x: x['case_order'].__setitem__(0, x['case_order'][1])),
                 ('healthy_digest', lambda x: x.update(healthy_preparation_sha256='0'*64)),
                 ('changed_sources', lambda x: x['source_sha256'].update({'scripts/coronary_case_data.py': '0'*64})),
                 ('wrong_split', lambda x: x.update(split='validation'))]
    with tempfile.TemporaryDirectory(prefix='hemo-cohort-') as temp:
        training.load_case, data.load_case = forbidden, forbidden
        try:
            for name, mutation in mutations:
                bad = copy.deepcopy(contract); mutation(bad)
                path = Path(temp)/(name+'.json'); path.write_text(json.dumps(bad))
                try: cohort.load_cohort(path)
                except ValueError: checks.append('reject_before_targets_'+name)
                else: raise AssertionError(name)
        finally: training.load_case, data.load_case = original_case_load, original_healthy_load
    result = {'schema': 'hemo-coronary-training-cohort-audit-v1', 'passed': True,
              'checks': checks, 'numpy_files_read': seen, 'cohort_sha256': data.sha(root/'cohort.json'),
              'preparation_sha256': data.sha(root/'preparation.json'),
              'script_sha256': data.sha(__file__), 'validation_assets_loaded': False,
              'evaluation_assets_loaded': False, 'model_training_performed': False, 'scientific_acceptance': False}
    with output.open('x') as f: json.dump(result, f, indent=2); f.write('\n')
    print(json.dumps({'passed': True, 'checks': len(checks)}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); torch.set_num_threads(4); audit(args.root, args.output)
