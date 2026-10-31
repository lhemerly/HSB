#!/usr/bin/env python3
"""Audit the fixed midpoint FSI fluid-algebraic tolerance follow-up."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv) != 5:
        raise SystemExit('usage: audit_objective_midpoint_algebraic.py TRACE BASELINE PLAN OUTPUT')
    raw, base_raw, plan = (Path(x).read_bytes() for x in sys.argv[1:4])
    data, baseline = json.loads(raw), json.loads(base_raw)
    assert baseline['completed'] and baseline['steps'] == [1, 2, 4, 8, 16]
    assert baseline['cases'][1]['name'] == 'tight-100'
    report = {'trace_sha256': hashlib.sha256(raw).hexdigest(), 'baseline_sha256': hashlib.sha256(base_raw).hexdigest(),
              'plan_sha256': hashlib.sha256(plan).hexdigest(), 'numpy_version': np.__version__,
              'scope': 'One fixed-grid synthetic midpoint FSI pressure ramp with a tighter sparse residual target. Adjacent differences are not exact errors; no spatial, full-cycle, anatomical or clinical validation.'}
    if not data['completed']:
        assert data['failed_steps'] in baseline['steps'] and isinstance(data['error'], str)
        report.update({'completed':False,'passed':False,'failed_steps':data['failed_steps'],'error':data['error']})
    else:
        assert data['steps'] == baseline['steps'] and data['duration_s'] == baseline['duration_s'] == 0.01
        assert data['ratio_limit'] == 0.8 and data['linear_target'] == 1e-13 and len(data['series']) == 5
        fields = ('velocity','pressure','displacement','solid_velocity')
        gates, sensitivity_gates = [], []
        for k,field in enumerate(fields):
            current=[np.asarray(x[field],dtype=float) for x in data['series']]
            prior=[np.asarray(x[field],dtype=float) for x in baseline['cases'][1]['series']]
            assert all(a.shape==current[0].shape and np.isfinite(a).all() for a in current)
            assert all(a.shape==b.shape and np.isfinite(b).all() for a,b in zip(current,prior))
            adjacent=[float(np.linalg.norm(a-b)) for a,b in zip(current,current[1:])]
            matched=[float(np.linalg.norm(a-b)) for a,b in zip(current,prior)]
            assert np.allclose(adjacent,data['differences'][k],rtol=1e-11,atol=1e-20)
            gate=adjacent[0]>0 and all(b<=0.8*a for a,b in zip(adjacent,adjacent[1:]))
            sensitivity=adjacent[-1]>0 and matched[-1]<=0.25*adjacent[-1]
            gates.append(bool(gate));sensitivity_gates.append(bool(sensitivity))
            report[field]={'adjacent_l2':adjacent,'ratios':[b/a if a else None for a,b in zip(adjacent,adjacent[1:])],
                           'matched_baseline_l2':matched,'refinement_gate_passed':bool(gate),'sensitivity_gate_passed':bool(sensitivity)}
        assert gates==data['gates']
        for row in data['series']:
            assert row['iterations']>0 and row['max_sparse_iterations']>0
            assert all(np.isfinite(row[key]) for key in ('max_power','max_wall','max_endpoint','max_temporal_work','max_displacement_residual','max_algebraic_residual'))
            assert row['max_power']<1e-9 and row['max_wall']<=1e-10 and row['max_endpoint']<=1e-6
            assert row['max_displacement_residual']<=1e-13 and row['max_algebraic_residual']<=1e-10
        report.update({'completed':True,'passed':all(gates) and all(sensitivity_gates),'refinement_gates':gates,'sensitivity_gates':sensitivity_gates,
                       'max_algebraic_residual':max(row['max_algebraic_residual'] for row in data['series']),
                       'max_sparse_iterations':max(row['max_sparse_iterations'] for row in data['series']),
                       'iterations':[row['iterations'] for row in data['series']]})
    Path(sys.argv[4]).write_text(json.dumps(report,indent=2,sort_keys=True)+'\n')
    print('independent algebraic audit passed; study passed:',report['passed'])


if __name__ == '__main__':
    main()
