#!/usr/bin/env python3
"""Rebuild frozen owners and integrate endpoint moments cell by cell."""
import argparse
import json
import resource
import time
from pathlib import Path

import numpy as np

from coronary_cycle_outlet_strata import ROOT, SAMPLING, PREVIOUS, PREVIOUS_AUDIT, PLAN, sha


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('--run', required=True, type=Path)
    args = parser.parse_args()
    start = time.monotonic()
    r = json.loads((args.run/'result.json').read_text())
    assert sha(PLAN) == r['plan_sha256'] and sha('scripts/coronary_cycle_outlet_strata.py') == r['script_sha256']
    assert sha(PREVIOUS) == r['prior_result_sha256'] and sha(PREVIOUS_AUDIT) == r['prior_audit_sha256']
    for path, digest in r['input_sha256'].items():
        assert sha(path) == digest
    contract = json.loads((SAMPLING/'sampling-contract.json').read_text())
    native_root = Path('data/native-geodesic-validation/healthy')
    native = json.loads((native_root/'checks.json').read_text())
    assert native['passed'] and native['geometry_only']
    assert sha(native_root/'checks.json') == sha('docs/evidence/native-geodesic-audit.json')
    labels = np.array([x['label'] for x in r['strata']], dtype=np.uint32)
    with np.load(SAMPLING/'sampling.npz', allow_pickle=False) as d:
        owner, weights = d['owner_outlet_label'], d['full_nodal_volume_source_cubed']
    best = np.full(len(owner), np.inf)
    rebuilt = np.zeros(len(owner), dtype=np.uint32)
    for label in labels:
        rel = f'native-0/group-{label}-distances.f64'
        path = native_root/rel
        assert sha(path) == native['output_sha256'][rel] == contract['input_sha256'][str(path)]
        distance = np.fromfile(path, dtype='<f8')
        assert distance.shape == owner.shape and np.isfinite(distance).all()
        choose = distance < best
        rebuilt[choose] = label
        best[choose] = distance[choose]
    np.testing.assert_array_equal(rebuilt, owner)
    bins = np.searchsorted(labels, rebuilt)
    with np.load(ROOT/'mesh.npz', allow_pickle=False) as d:
        positions, cells = d['positions'], d['cells']
    with np.load(ROOT/'witness-fields.npz', allow_pickle=False) as d:
        initial, final = d['velocity_10020'], d['velocity_11020']
    volume = np.zeros(len(labels)); base = volume.copy(); error = volume.copy()
    for start_cell in range(0, len(cells), 50000):
        c = cells[start_cell:start_cell+50000]
        xyz = positions[c]
        tet = np.abs(np.linalg.det(xyz[:, 1:]-xyz[:, :1]))/6
        assert np.isfinite(tet).all() and np.all(tet > 0)
        weight = np.broadcast_to(tet[:, None]/4, c.shape)
        i, f = initial[c], final[c]
        group = bins[c].ravel()
        volume += np.bincount(group, weights=weight.ravel(), minlength=len(labels))
        base += np.bincount(group, weights=(weight*np.sum(i*i, axis=2)).ravel(), minlength=len(labels))
        error += np.bincount(group, weights=(weight*np.sum((f-i)**2, axis=2)).ravel(), minlength=len(labels))
    count = np.bincount(bins, minlength=len(labels))
    maxima = {}
    for name, actual in (('node_count', count), ('volume', volume),
                         ('initial_squared_norm', base), ('difference_squared_norm', error)):
        expected = np.array([x[name] for x in r['strata']])
        np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-12)
        maxima[name] = float(np.max(np.abs(actual-expected)))
    for name, actual in (('volume_fraction', volume/volume.sum()),
                         ('fraction_squared_error', error/error.sum()),
                         ('relative_l2', np.sqrt(error/base))):
        expected = np.array([x[name] for x in r['strata']])
        np.testing.assert_allclose(actual, expected, rtol=1e-10, atol=1e-12)
        maxima[name] = float(np.max(np.abs(actual-expected)))
    for group in r['name_groups']:
        sel = np.isin(labels, group['outlet_labels'])
        np.testing.assert_allclose([volume[sel].sum(), base[sel].sum(), error[sel].sum()],
                                   [group['volume'], group['initial_squared_norm'], group['difference_squared_norm']],
                                   rtol=1e-10, atol=1e-12)
        np.testing.assert_allclose([volume[sel].sum()/volume.sum(), error[sel].sum()/error.sum(),
                                    np.sqrt(error[sel].sum()/base[sel].sum())],
                                   [group['volume_fraction'], group['fraction_squared_error'], group['relative_l2']],
                                   rtol=1e-10, atol=1e-12)
    np.testing.assert_allclose(np.sqrt(error.sum()/base.sum()), r['full_volume_relative_l2'], rtol=1e-10)
    result = {'schema': 'coronary-cycle-outlet-strata-audit-v1', 'passed': True,
              'diagnostic_sha256': sha(args.run/'result.json'), 'audit_script_sha256': sha(__file__),
              'distance_arrays_verified': len(labels), 'nodes_verified': len(owner),
              'cells_integrated': len(cells), 'max_absolute_differences': maxima,
              'independent_full_volume_relative_l2': float(np.sqrt(error.sum()/base.sum())),
              'unchanged_failed_gates': r['unchanged_failed_gates'],
              'physical_units_verified': False, 'timestamps_verified': False,
              'clinical_validation': False, 'reserved_evaluation_loaded': False,
              'wall_seconds': time.monotonic()-start,
              'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (args.run/'audit.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps(result))


if __name__ == '__main__':
    main()
