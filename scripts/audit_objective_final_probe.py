#!/usr/bin/env python3
"""Independently check the final fixed-point trace and prior accepted prefix."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv) != 4:
        raise SystemExit('usage: audit_objective_final_probe.py FINAL_JSON PRIOR_JSON OUTPUT_JSON')
    raw = Path(sys.argv[1]).read_bytes()
    prior_raw = Path(sys.argv[2]).read_bytes()
    data, prior = json.loads(raw), json.loads(prior_raw)
    diag = data['diagnostic']
    assert diag['status'] == 'prefix_only'
    assert len(data['observations']) == 8 and data['observations'] == prior['observations']
    probes = diag['probes']
    assert len(probes) == 5
    results = []
    for probe in probes:
        events = probe['iterations']
        assert events and len(events) <= 50
        for i, event in enumerate(events):
            assert event['iteration'] == i + 1
            guess = np.asarray(event['guess']); residual = np.asarray(event['candidate']) - guess
            assert abs(float(np.max(np.abs(residual))) - event['residual_m']) < 1e-25
            if event['check'] == 'Displacement':
                assert event['residual_m'] > event['tolerance_m']
            if i + 1 < len(events):
                nxt = events[i + 1]
                assert float(np.max(np.abs(np.asarray(nxt['guess']) - (guess + nxt['relaxation_factor'] * residual)))) < 1e-25
        results.append({'axis': probe['axis'], 'sign': probe['sign'], 'result': probe['result'],
                        'iterations': len(events), 'first_residual_m': events[0]['residual_m'],
                        'last_residual_m': events[-1]['residual_m']})
    assert results[0]['iterations'] == 50 and results[0]['result']['status'] == 'rejected'
    assert results[1]['result']['status'] == results[2]['result']['status'] == 'accepted'
    pe = diag['pressure_probes']
    assert len(pe) == 1 and pe[0]['fsi_evaluations'] == 1
    assert pe[0]['error'] == 'Numerical("FSI coupling did not converge")'
    assert diag['pressure_result']['status'] == 'rejected'
    output = {'final_trace_sha256': hashlib.sha256(raw).hexdigest(),
              'prior_trace_sha256': hashlib.sha256(prior_raw).hexdigest(),
              'prefix_steps': 8, 'probes': results, 'pressure_probe_count': len(pe),
              'scope': 'Arithmetic and prefix comparison for a synthetic trace, not proof of physical convergence.'}
    Path(sys.argv[3]).write_text(json.dumps(output, indent=2, sort_keys=True) + '\n')
    print('final objective FSI trace audit passed')


if __name__ == '__main__':
    main()
