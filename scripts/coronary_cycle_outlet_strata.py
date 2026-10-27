#!/usr/bin/env python3
"""Summarize a frozen development-case endpoint mismatch by outlet stratum."""
import argparse
import hashlib
import json
import resource
import time
from pathlib import Path

import numpy as np

ROOT = Path('data/coronary-healthy-validation/prepared-v5')
SAMPLING = Path('data/healthy-case-validation/prepared')
PREVIOUS = Path('docs/evidence/coronary-cycle-closure.json')
PREVIOUS_AUDIT = Path('docs/evidence/coronary-cycle-closure-audit.json')
PLAN = Path('docs/coronary-cycle-outlet-strata-plan.md')


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def grouped_moments(owner, labels, weights, initial, final):
    owner, labels = np.asarray(owner), np.asarray(labels)
    weights, initial, final = (np.asarray(x, dtype=np.float64)
                               for x in (weights, initial, final))
    if (labels.ndim != 1 or not len(labels) or not np.issubdtype(labels.dtype, np.integer)
            or np.any(labels[1:] <= labels[:-1]) or owner.ndim != 1
            or not np.issubdtype(owner.dtype, np.integer) or weights.shape != owner.shape
            or initial.shape != (len(owner), 3) or final.shape != initial.shape
            or not np.isfinite(weights).all() or np.any(weights <= 0)
            or not np.isfinite(initial).all() or not np.isfinite(final).all()):
        raise ValueError('invalid partition, weights or fields')
    bins = np.searchsorted(labels, owner)
    if np.any(bins >= len(labels)) or not np.array_equal(labels[bins], owner):
        raise ValueError('unknown owner label')
    count = np.bincount(bins, minlength=len(labels))
    volume = np.bincount(bins, weights=weights, minlength=len(labels))
    base = np.bincount(bins, weights=weights*np.sum(initial*initial, axis=1), minlength=len(labels))
    error = np.bincount(bins, weights=weights*np.sum((final-initial)**2, axis=1), minlength=len(labels))
    if np.any(count == 0) or np.any(volume <= 0) or np.any(base <= 0) or not np.isfinite(base+error).all():
        raise ValueError('empty, zero-norm or nonfinite stratum')
    return count, volume, base, error


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    prev = json.loads(PREVIOUS.read_text())
    audit = json.loads(PREVIOUS_AUDIT.read_text())
    prep = json.loads((ROOT/'preparation.json').read_text())
    contract = json.loads((SAMPLING/'sampling-contract.json').read_text())
    assert prev['case'] == prep['case'] == '0066_H_CORO_H'
    assert prev['failed_gates'] == ['end_start_velocity', 'end_start_mean_free_pressure']
    assert audit['passed'] and audit['diagnostic_sha256'] == sha(PREVIOUS)
    assert prev['prepared_manifest_sha256'] == sha(ROOT/'preparation.json')
    assert contract['sampling_sha256'] == sha(SAMPLING/'sampling.npz')
    for name, digest in prev['input_sha256'].items():
        assert sha(ROOT/name) == digest
    for name in ('preparation.json', 'mesh.npz'):
        assert contract['input_sha256'][str(ROOT/name)] == sha(ROOT/name)
    ports = [p for p in prep['ports'] if not p['is_inlet']]
    labels = np.array([p['label'] for p in ports], dtype=np.uint32)
    assert len(labels) == 25 and np.all(labels[1:] > labels[:-1])
    with np.load(SAMPLING/'sampling.npz', allow_pickle=False) as data:
        owner = data['owner_outlet_label']
        weights = data['full_nodal_volume_source_cubed']
    with np.load(ROOT/'witness-fields.npz', allow_pickle=False) as data:
        initial, final = data['velocity_10020'], data['velocity_11020']
    count, volume, base, error = grouped_moments(owner, labels, weights, initial, final)
    total_volume, total_base, total_error = map(float, (volume.sum(), base.sum(), error.sum()))
    assert total_error > 0
    np.testing.assert_allclose(total_volume, prev['source_volume'], rtol=1e-10)
    np.testing.assert_allclose(np.sqrt(total_error/total_base),
                               prev['full_volume_end_start']['velocity_relative_l2'], rtol=1e-10)
    groups = {'aorta': [], 'LAD': [], 'LCX': [], 'RCA': []}
    strata = []
    for i, port in enumerate(ports):
        name = port['name']
        group = 'aorta' if name == 'aorta' else next((g for g in ('LAD', 'LCX', 'RCA') if name.startswith(g)), None)
        assert group is not None
        groups[group].append(i)
        strata.append({'label': int(labels[i]), 'name': name, 'name_group': group,
                       'node_count': int(count[i]), 'volume': float(volume[i]),
                       'initial_squared_norm': float(base[i]), 'difference_squared_norm': float(error[i]),
                       'volume_fraction': float(volume[i]/total_volume),
                       'fraction_squared_error': float(error[i]/total_error),
                       'relative_l2': float(np.sqrt(error[i]/base[i]))})
    summaries = []
    for name, indices in groups.items():
        assert indices
        v, b, e = map(float, (volume[indices].sum(), base[indices].sum(), error[indices].sum()))
        summaries.append({'name_group': name, 'outlet_labels': labels[indices].tolist(),
                          'node_count': int(count[indices].sum()), 'volume': v,
                          'initial_squared_norm': b, 'difference_squared_norm': e,
                          'volume_fraction': v/total_volume, 'fraction_squared_error': e/total_error,
                          'relative_l2': float(np.sqrt(e/b))})
    report = {'schema': 'coronary-cycle-outlet-strata-v1', 'case': prep['case'],
              'plan_sha256': sha(PLAN), 'script_sha256': sha(__file__),
              'prior_result_sha256': sha(PREVIOUS), 'prior_audit_sha256': sha(PREVIOUS_AUDIT),
              'input_sha256': {str(p): sha(p) for p in (ROOT/'preparation.json', ROOT/'mesh.npz', ROOT/'witness-fields.npz', SAMPLING/'sampling-contract.json', SAMPLING/'sampling.npz')},
              'strata': strata, 'name_groups': summaries,
              'total_volume': total_volume, 'initial_squared_norm': total_base,
              'difference_squared_norm': total_error, 'full_volume_relative_l2': float(np.sqrt(total_error/total_base)),
              'unchanged_failed_gates': prev['failed_gates'], 'physical_units_verified': False,
              'timestamps_verified': False, 'clinical_validation': False,
              'reserved_evaluation_loaded': False, 'wall_seconds': time.monotonic()-start,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (args.output/'result.json').write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'full_volume_relative_l2': report['full_volume_relative_l2'], 'name_groups': summaries}))


if __name__ == '__main__':
    main()
