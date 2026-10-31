#!/usr/bin/env python3
"""Compare three finite-strain objective-cycle traces at shared times."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np


# Resolution of the shared-time reduction test, not bounds on physical error.
FLOORS = {
    'port_pressures_pa': 1e-12,
    'compartment_volumes_m3': 1e-23,
    'solid_displacement': 1e-18,
    'solid_velocity': 1e-15,
    'fluid_velocity': 1e-15,
    'interface_wall_velocity': 1e-15,
    'fluid_pressure': 1e-12,
}


def main():
    if len(sys.argv) != 5:
        raise SystemExit('usage: audit_hyperelastic_time_refinement.py OUTPUT COARSE MEDIUM FINE')
    paths = [Path(p) for p in sys.argv[2:]]
    raw = [p.read_bytes() for p in paths]
    data = [json.loads(b) for b in raw]
    assert all(d['schema'] == 'hyperelastic-objective-active-synthetic-v1' for d in data)
    assert all(d['steps'] == len(d['observations']) and d['steps'] > 0 for d in data)
    assert data[1]['steps'] == 2 * data[0]['steps'] and data[2]['steps'] == 2 * data[1]['steps']
    metadata = [{k: v for k, v in d.items() if k not in ('steps', 'observations')} for d in data]
    assert metadata[0] == metadata[1] == metadata[2]
    period = data[0]['period_s']
    assert np.isfinite(period) and period > 0
    for d in data:
        dt = period / d['steps']
        for i, row in enumerate(d['observations']):
            assert abs(row['time_s'] - (i + 1) * dt) < 1e-13 and abs(row['dt_s'] - dt) < 1e-15
    comparisons = []
    for coarse, fine in zip(data, data[1:]):
        values = {}
        for field in FLOORS:
            a = np.asarray([r[field] for r in coarse['observations']], dtype=float)
            b = np.asarray([fine['observations'][2 * i + 1][field] for i in range(coarse['steps'])], dtype=float)
            assert a.shape == b.shape and a.size > 0 and np.isfinite(a).all() and np.isfinite(b).all()
            diff = float(np.max(np.abs(a - b)))
            scale = float(max(np.max(np.abs(a)), np.max(np.abs(b))))
            values[field] = {'maximum_difference': diff, 'sampled_peak': scale,
                             'difference_over_peak': diff / scale if scale else None}
        comparisons.append({'coarse_steps': coarse['steps'], 'fine_steps': fine['steps'], 'fields': values})
    checks = {}
    for field, floor in FLOORS.items():
        previous = comparisons[0]['fields'][field]['maximum_difference']
        current = comparisons[1]['fields'][field]['maximum_difference']
        checks[field] = {'floor': floor, 'passed': current <= max(floor, previous)}
    result = {
        'inputs': [{'filename': p.name, 'sha256': hashlib.sha256(b).hexdigest(), 'steps': d['steps']}
                   for p, b, d in zip(paths, raw, data)],
        'comparisons': comparisons, 'reduction_checks': checks,
        'passed': all(v['passed'] for v in checks.values()),
        'scope': 'Shared-time step refinement of a synthetic passive-wall, 0D-activated fixture; not an exact-solution error bound, spatial convergence, external-solver comparison or clinical validation.',
    }
    with Path(sys.argv[1]).open('x') as out:
        json.dump(result, out, indent=2, sort_keys=True, allow_nan=False)
        out.write('\n')
    if not result['passed']:
        raise SystemExit('shared-time reduction check failed')
    print('shared-time reduction checks passed')


if __name__ == '__main__':
    main()
