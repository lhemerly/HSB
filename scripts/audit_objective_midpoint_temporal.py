#!/usr/bin/env python3
"""Recompute fixed-grid midpoint FSI refinement indicators and declared gates."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv) != 4:
        raise SystemExit('usage: audit_objective_midpoint_temporal.py TRACE PLAN OUTPUT')
    raw = Path(sys.argv[1]).read_bytes()
    plan = Path(sys.argv[2]).read_bytes()
    data = json.loads(raw)
    assert data['steps'] == [1, 2, 4, 8, 16] and data['duration_s'] == 0.01
    result = {'trace_sha256': hashlib.sha256(raw).hexdigest(), 'plan_sha256': hashlib.sha256(plan).hexdigest(),
              'numpy_version': np.__version__, 'steps': data['steps'], 'duration_s': data['duration_s'],
              'scope': 'One synthetic fixed-grid pressure-ramp FSI startup. Adjacent differences are not exact errors; no spatial, full-cycle, anatomical or clinical convergence is established.'}
    if not data['completed']:
        assert data['failed_steps'] in data['steps'] and isinstance(data['error'], str)
        result.update({'completed': False, 'passed': False, 'failed_steps': data['failed_steps'], 'error': data['error']})
    else:
        assert len(data['series']) == 5 and data['ratio_limit'] == 0.8
        fields = ('velocity', 'pressure', 'displacement', 'solid_velocity')
        gates = []
        for field in fields:
            values = [np.asarray(row[field], dtype=float) for row in data['series']]
            assert all(v.shape == values[0].shape and np.isfinite(v).all() for v in values)
            differences = [float(np.linalg.norm(a - b)) for a, b in zip(values, values[1:])]
            assert np.allclose(differences, data[field + '_adjacent_l2'], rtol=1e-11, atol=1e-20)
            gate = differences[0] > 0 and all(b <= 0.8 * a for a, b in zip(differences, differences[1:]))
            ratios = [b / a if a else None for a, b in zip(differences, differences[1:])]
            gates.append(bool(gate))
            result[field] = {'adjacent_l2': differences, 'ratios': ratios, 'gate_passed': bool(gate)}
        assert gates == data['gates']
        for row in data['series']:
            assert row['iterations'] > 0 and all(np.isfinite(row[key]) for key in ('max_power', 'max_wall', 'max_endpoint', 'max_temporal_work'))
            assert row['max_power'] < 1e-9 and row['max_wall'] <= 1e-8 and row['max_endpoint'] <= 1e-6
        result.update({'completed': True, 'passed': all(gates), 'gates': gates,
                       'iterations': [row['iterations'] for row in data['series']],
                       'max_power_w': max(row['max_power'] for row in data['series']),
                       'max_wall_m_s': max(row['max_wall'] for row in data['series']),
                       'max_endpoint_tangent_mismatch_m_s': max(row['max_endpoint'] for row in data['series']),
                       'max_temporal_interface_work_mismatch_j': max(row['max_temporal_work'] for row in data['series'])})
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('independent temporal audit passed; study passed:', result['passed'])


if __name__ == '__main__':
    main()
