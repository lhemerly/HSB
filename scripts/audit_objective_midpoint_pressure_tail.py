#!/usr/bin/env python3
"""Audit a frozen midpoint pressure-tail diagnostic; no solver code is imported."""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np

FIELDS = ('velocity', 'pressure', 'displacement', 'solid_velocity')
STEPS = [1, 2, 4, 8, 16]
LIMITS = [1e-8, 1e-9, 1e-11]
NAMES = ['pressure-1e-8', 'pressure-1e-9', 'pressure-1e-11']


def finite_array(value):
    a = np.asarray(value, dtype=np.float64)
    assert a.size > 0 and np.isfinite(a).all()
    return a


def vector_difference(a, b):
    a, b = finite_array(a), finite_array(b)
    assert a.shape == b.shape
    return b - a


def stats(v):
    v = finite_array(v).reshape(-1)
    mean = float(np.mean(v))
    return {'l2': float(np.linalg.norm(v)), 'mean_pa': mean,
            'mean_component_l2': abs(mean) * math.sqrt(v.size),
            'mean_free_l2': float(np.linalg.norm(v - mean)),
            'max_abs': float(np.max(np.abs(v)))}


def cosine(a, b):
    a, b = finite_array(a).reshape(-1), finite_array(b).reshape(-1)
    assert a.shape == b.shape
    den = float(np.linalg.norm(a) * np.linalg.norm(b))
    return float(np.dot(a, b) / den) if den else None


def audit_step(row, limit):
    obs = row['observations']
    assert 2 <= len(obs) <= 30 and row['iterations'] == len(obs)
    assert [x['iteration'] for x in obs] == list(range(1, len(obs) + 1))
    previous = None
    for item in obs:
        assert item['check'] in {'Displacement', 'Geometry', 'WallVelocity', 'PressureIteration', 'KinematicsPassed'}
        p = finite_array(item['pressure_pa'])
        guess, candidate = finite_array(item['guess_displacement_m']), finite_array(item['candidate_displacement_m'])
        assert p.shape == (64,) and guess.shape == candidate.shape == (27, 3)
        residual = float(np.max(np.abs(candidate - guess)))
        assert math.isclose(residual, item['displacement_residual_m'], rel_tol=1e-12, abs_tol=1e-25)
        assert math.isclose(item['displacement_tolerance_m'], 1e-13, rel_tol=1e-14)
        assert math.isclose(item['relaxation_factor'], 0.7, rel_tol=1e-14)
        if previous is None:
            assert item['pressure_change_pa'] is None
        else:
            actual = float(np.max(np.abs(p - previous)))
            assert math.isclose(actual, item['pressure_change_pa'], rel_tol=1e-12, abs_tol=1e-18)
        if item['wall_mismatch_m_s'] is not None:
            assert math.isfinite(item['wall_mismatch_m_s']) and item['wall_mismatch_m_s'] >= 0
        previous = p
    assert obs[-1]['check'] == 'KinematicsPassed'
    assert np.array_equal(previous, finite_array(row['pressure']))
    assert math.isclose(row['pressure_change'], obs[-1]['pressure_change_pa'], rel_tol=1e-12, abs_tol=1e-18)
    assert row['pressure_change'] <= limit
    assert row['displacement_residual'] <= 1e-13
    assert math.isclose(row['displacement_residual'], obs[-1]['displacement_residual_m'], rel_tol=1e-12, abs_tol=1e-25)
    assert 0 <= row['wall'] <= 1e-10 and row['endpoint'] <= 1e-6
    assert 0 <= row['power'] < 1e-9 and 0 <= row['algebraic_residual'] <= 1e-10
    assert math.isfinite(row['temporal_work']) and row['temporal_work'] >= 0
    changes = [float(np.linalg.norm(finite_array(a['pressure_pa']) - finite_array(b['pressure_pa']))) for a, b in zip(obs, obs[1:])]
    ratios = [b/a if a else None for a, b in zip(changes, changes[1:])]
    return {'iterations':len(obs), 'last_l2_changes':changes[-4:], 'last_change_ratios':ratios[-3:]}


def main():
    if len(sys.argv) != 5:
        raise SystemExit('usage: audit_objective_midpoint_pressure_tail.py TRACE BASELINE PLAN OUTPUT')
    raw, baseline_raw, plan_raw = (Path(p).read_bytes() for p in sys.argv[1:4])
    data, baseline = json.loads(raw), json.loads(baseline_raw)
    assert baseline['completed'] and baseline['steps'] == STEPS
    report = {'trace_sha256':hashlib.sha256(raw).hexdigest(), 'baseline_sha256':hashlib.sha256(baseline_raw).hexdigest(), 'plan_sha256':hashlib.sha256(plan_raw).hexdigest(), 'numpy_version':np.__version__, 'scope':'Exploratory fixed-mesh synthetic midpoint pressure-tail diagnostic; not exact error, spatial, full-cycle, anatomical or clinical validation.'}
    if not data['completed']:
        assert data['failed_case'] in NAMES and data['failed_steps'] in STEPS and data['phase'] and data['error']
        report.update({'completed':False,'audit_integrity':'partial_failure_record','scientific_indicators_passed':False,'failed_case':data['failed_case'],'failed_steps':data['failed_steps'],'phase':data['phase'],'error':data['error']})
        Path(sys.argv[4]).write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
        print('study did not complete:',data['failed_case'],data['failed_steps'],data['phase'],data['error'])
        return
    assert data['steps']==STEPS and data['duration_s']==baseline['duration_s']==0.01
    cases=data['cases'];assert [c['name'] for c in cases]==NAMES
    arrays=[];steps_report=[];replay_max={}
    for i,case in enumerate(cases):
        assert case['limit_pa']==LIMITS[i] and len(case['series'])==len(STEPS)
        data_fields={field:[] for field in FIELDS}; summaries=[]
        for n,row in zip(STEPS,case['series']):
            assert row['steps']==n and len(row['step_records'])==n
            for field in FIELDS:data_fields[field].append(finite_array(row[field]))
            assert data_fields['pressure'][-1].shape==(64,)
            for index,step in enumerate(row['step_records']):
                assert math.isclose(step['dt_s'],0.01/n,rel_tol=1e-14)
                assert math.isclose(step['time_start_s'],index*0.01/n,rel_tol=0,abs_tol=1e-14)
                audit_step(step,LIMITS[i])
            assert np.array_equal(data_fields['pressure'][-1],finite_array(row['step_records'][-1]['pressure']))
            assert len(row['same_input'])==(2 if i==2 else 0)
            if i==2:
                assert [x['name'] for x in row['same_input']]==NAMES[:2]
                for j,alt in enumerate(row['same_input']):
                    assert alt['limit_pa']==LIMITS[j]
                    assert alt['time_start_s']==row['step_records'][-1]['time_start_s'] and alt['dt_s']==row['step_records'][-1]['dt_s']
                    assert alt['shared_input']==row['step_records'][-1]['shared_input'] and alt['shared_input'] is not None
                    for field in FIELDS:assert finite_array(alt[field]).shape==data_fields[field][-1].shape
                    audit_step(alt,LIMITS[j])
            summaries.append({'steps':n,'total_iterations':sum(s['iterations'] for s in row['step_records']),'final_step':audit_step(row['step_records'][-1],LIMITS[i])})
        if i<2:
            for field in FIELDS:
                maximum=max(float(np.max(np.abs(vector_difference(old[field],new)))) for old,new in zip(baseline['cases'][i]['series'],data_fields[field]))
                assert maximum <= 1e-12
                replay_max[f'{case["name"]}:{field}']=maximum
        arrays.append(data_fields);steps_report.append({'name':case['name'],'levels':summaries})
    refinement={}
    for i in (1,2):
        entry={}
        for field in FIELDS:
            values=arrays[i][field];differences=[float(np.linalg.norm(b-a)) for a,b in zip(values,values[1:])]
            assert all(math.isfinite(d) for d in differences)
            ratios=[b/a if a else None for a,b in zip(differences,differences[1:])]
            entry[field]={'adjacent_l2':differences,'ratios':ratios,'gate_passed':differences[0]>0 and all(b<=0.8*a for a,b in zip(differences,differences[1:]))}
        refinement[NAMES[i]]=entry
    sensitivity={}
    for field in FIELDS:
        full=float(np.linalg.norm(arrays[2][field][-1]-arrays[1][field][-1]));den=refinement[NAMES[1]][field]['adjacent_l2'][-1]
        sensitivity[field]={'finest_l2':full,'reference_temporal_l2':den,'gate_passed':den>0 and full<=0.25*den}
    attribution=[]
    for k,n in enumerate(STEPS):
        ref=arrays[2]['pressure'][k];low=arrays[1]['pressure'][k]
        alt=finite_array(cases[2]['series'][k]['same_input'][1]['pressure'])
        full=ref-low;local=ref-alt;history=alt-low
        assert np.allclose(full,local+history,rtol=1e-12,atol=1e-18)
        attribution.append({'steps':n,'full':stats(full),'same_input_final_step':stats(local),'history_associated':stats(history),'full_vs_local_cosine':cosine(full,local),'full_vs_history_cosine':cosine(full,history),'local_over_full':float(np.linalg.norm(local)/np.linalg.norm(full)) if np.linalg.norm(full) else None,'same_input_final_step_1e-8':stats(ref-finite_array(cases[2]['series'][k]['same_input'][0]['pressure']))})
    passed=all(x['gate_passed'] for v in refinement.values() for x in v.values()) and all(x['gate_passed'] for x in sensitivity.values())
    report.update({'completed':True,'audit_integrity':'passed','scientific_indicators_passed':bool(passed),'replay_max_abs':replay_max,'refinement':refinement,'sensitivity_1e_9_vs_1e_11':sensitivity,'pressure_attribution':attribution,'iteration_summaries':steps_report})
    Path(sys.argv[4]).write_text(json.dumps(report,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print('independent audit passed; scientific indicators passed:',passed)


if __name__ == '__main__':
    main()
