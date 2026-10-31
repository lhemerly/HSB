#!/usr/bin/env python3
"""Independently recompute midpoint FSI tolerance and refinement indicators."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv) != 5:
        raise SystemExit('usage: audit_objective_midpoint_pressure_iteration.py TRACE BASELINE PLAN OUTPUT')
    raw, base_raw, plan = (Path(x).read_bytes() for x in sys.argv[1:4])
    data, baseline = json.loads(raw), json.loads(base_raw)
    assert baseline['completed'] and baseline['steps'] == [1, 2, 4, 8, 16]
    report = {'trace_sha256': hashlib.sha256(raw).hexdigest(), 'baseline_sha256': hashlib.sha256(base_raw).hexdigest(),
              'plan_sha256': hashlib.sha256(plan).hexdigest(), 'numpy_version': np.__version__,
              'scope': 'Fixed-grid synthetic pressure-ramp FSI pressure-iterate sensitivity. Adjacent differences are not exact errors; no spatial, full-cycle, anatomical or clinical validation.'}
    if not data['completed']:
        assert data['case'] in ('pressure-1e-8', 'pressure-1e-9') and data['failed_steps'] in baseline['steps']
        report.update({'completed': False, 'passed': False, 'failed_case': data['case'],
                       'failed_steps': data['failed_steps'], 'error': data['error']})
    else:
        assert data['steps'] == baseline['steps'] and data['duration_s'] == baseline['duration_s'] == 0.01
        assert data['ratio_limit'] == 0.8 and data['sensitivity_limit'] == 0.25
        cases = data['cases']
        assert [case['name'] for case in cases] == ['pressure-1e-8', 'pressure-1e-9']
        fields = ('velocity', 'pressure', 'displacement', 'solid_velocity')
        values, all_diffs, all_gates, results = [], [], [], []
        for index, case in enumerate(cases):
            assert len(case['series']) == 5
            field_values, diffs, gates, field_report = [], [], [], {}
            for k, field in enumerate(fields):
                arrays = [np.asarray(row[field], dtype=float) for row in case['series']]
                assert all(a.shape == arrays[0].shape and np.isfinite(a).all() for a in arrays)
                differences = [float(np.linalg.norm(a - b)) for a, b in zip(arrays, arrays[1:])]
                assert np.allclose(differences, case['differences'][k], rtol=1e-11, atol=1e-20)
                gate = differences[0] > 0 and all(b <= 0.8*a for a,b in zip(differences,differences[1:]))
                field_values.append(arrays);diffs.append(differences);gates.append(bool(gate))
                field_report[field] = {'adjacent_l2':differences,'ratios':[b/a if a else None for a,b in zip(differences,differences[1:])], 'gate_passed':bool(gate)}
            assert gates == case['gates']
            for steps, row in zip(data['steps'], case['series']):
                assert 2 * steps <= row['iterations'] <= 30 * steps and all(np.isfinite(row[key]) for key in ('max_power','max_wall','max_endpoint','max_temporal_work','max_displacement_residual','max_algebraic_residual'))
                assert row['max_power'] < 1e-9 and row['max_wall'] <= 1e-10
                assert row['max_endpoint'] <= 1e-6 and row['max_displacement_residual'] <= 1e-13
                assert row['max_algebraic_residual'] <= 1e-10
                assert np.isfinite(row['max_pressure_iteration_change']) and 0 <= row['max_pressure_iteration_change'] <= [1e-8,1e-9][index]
            values.append(field_values);all_diffs.append(diffs);all_gates.append(gates)
            results.append({'name':case['name'],'fields':field_report,'iterations':[x['iterations'] for x in case['series']],
                            'max_wall_m_s':max(x['max_wall'] for x in case['series']),
                            'max_displacement_residual_m':max(x['max_displacement_residual'] for x in case['series']),
                            'max_algebraic_residual':max(x['max_algebraic_residual'] for x in case['series']),
                            'max_pressure_iteration_change_pa':max(x['max_pressure_iteration_change'] for x in case['series'])})
        sensitivity, sensitivity_gates, baseline_deltas = [], [], {}
        for k,field in enumerate(fields):
            matched = [float(np.linalg.norm(a-b)) for a,b in zip(values[0][k], values[1][k])]
            sensitivity.append(matched[-1])
            gate = all_diffs[0][k][-1] > 0 and matched[-1] <= 0.25*all_diffs[0][k][-1]
            sensitivity_gates.append(bool(gate))
            original = [np.asarray(row[field],dtype=float) for row in baseline['series']]
            assert all(a.shape == b.shape for a,b in zip(original, values[0][k]))
            baseline_deltas[field] = {'baseline_to_pressure_1e_8':[float(np.linalg.norm(a-b)) for a,b in zip(original,values[0][k])],
                                      'pressure_1e_8_to_1e_9':matched,'finest_sensitivity_gate_passed':bool(gate)}
        assert np.allclose(sensitivity,data['sensitivity'],rtol=1e-11,atol=1e-20)
        assert sensitivity_gates == data['sensitivity_gates']
        report.update({'completed':True,'passed':all(all(g) for g in all_gates) and all(sensitivity_gates),
                       'cases':results,'sensitivity_gates':sensitivity_gates,'matched_endpoint_differences':baseline_deltas})
    Path(sys.argv[4]).write_text(json.dumps(report, indent=2, sort_keys=True)+'\n')
    print('independent pressure iteration audit passed; study passed:',report['passed'])


if __name__ == '__main__':
    main()
