#!/usr/bin/env python3
"""Inspect fine synthetic FSI refinements; successive differences are not true errors."""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np

FIELDS = ('solid_displacement_m','solid_velocity_m_s','fluid_velocity_m_s','fluid_pressure_pa','circulation_pressure_pa')

def array(value):
    result = np.asarray(value, dtype=float).reshape(-1)
    if not len(result) or not np.isfinite(result).all(): raise ValueError('invalid array')
    return result

def main():
    directory, modal_dir, isolation, output = map(Path, sys.argv[1:5])
    isolation_run=json.loads((isolation/'run.json').read_text())
    prior_eight=isolation/'fine-8.json'
    if hashlib.sha256(prior_eight.read_bytes()).hexdigest()!=isolation_run['result_sha256']['fine-8.json']:
        raise ValueError('prior replay source mismatch')
    replay=json.loads((directory/'replay-eight.json').read_text())['cases'][0]['result']
    prior=json.loads(prior_eight.read_text())['cases'][0]['result']
    if replay!=prior: raise ValueError('iterative runner differs from the prior 8-step result')
    cases = [json.loads((directory/f'fine-{n}.json').read_text())['cases'][0] for n in (32,64,128,256)]
    if [c['steps'] for c in cases] != [32,64,128,256]: raise ValueError('missing resolution')
    max_pressure = max_total = max_source = max_integral = 0.0
    network_counts=[]
    for case in cases:
        if case['time_scheme'] != 'Midpoint' or case['profile'] != 'Linear' or abs(case['network_max_step_s']-1.5625e-6)>1e-18:
            raise ValueError('incompatible case')
        rows=case['result']['steps']
        if len(rows)!=case['steps'] or abs(case['result']['time_s']-0.0004)>1e-14: raise ValueError('wrong endpoint')
        network_counts.append(sum(r['accepted_network_steps'] for r in rows))
        for row in rows:
            max_pressure=max(max_pressure,abs(row['pressure_residual_pa']))
            max_total=max(max_total,abs(row['volume_change_m3']))
            max_source=max(max_source,abs(row['source_residual_m3']))
            for a,b,v in zip(row['source_start_m3_s'],row['source_end_m3_s'],row['relative_volume_m3']):
                max_integral=max(max_integral,abs((a+b)*0.5*case['dt_s']-v))
    if max_pressure>1e-5 or max_total>1e-18 or max_source>1e-18 or max_integral>1e-25: raise ValueError('ledger tolerance exceeded')
    comparisons={}
    for field in FIELDS:
        values=[array(c['result'][field]) for c in cases]
        if any(x.shape!=values[0].shape for x in values): raise ValueError('field shapes differ')
        diff=[float(np.max(np.abs(a-b))) for a,b in zip(values,values[1:])]
        ratios=[a/b if b>0 else None for a,b in zip(diff,diff[1:])]
        comparisons[field]={'successive_max_absolute':diff,'successive_ratios':ratios,
                            'apparent_orders':[math.log2(r) if r is not None and r>0 else None for r in ratios]}
    record=json.loads((modal_dir/'run.json').read_text())
    for name in ('fixture.json','audit.json'):
        if hashlib.sha256((modal_dir/name).read_bytes()).hexdigest()!=record['result_sha256'][name]: raise ValueError('modal artifact mismatch')
    fixture=json.loads((modal_dir/'fixture.json').read_text()); m=np.array(fixture['mass_kg']);K=np.array(fixture['stiffness_columns_n_per_m']).T
    fixed=set(fixture['fixed_dofs']);free=np.array([i for i in range(3*len(m)) if i not in fixed]);mass=np.repeat(m,3)[free]
    lam,vectors=np.linalg.eigh(K[np.ix_(free,free)]/np.sqrt(np.outer(mass,mass)));omega=np.sqrt(lam)
    us=[array(c['result']['solid_displacement_m'])[free] for c in cases];modal=[]
    for a,b in zip(us,us[1:]):
        coefficients=vectors.T@(np.sqrt(mass)*(b-a)); squared=coefficients**2
        if squared.sum()==0:raise ValueError('zero modal difference')
        i=int(np.argmax(squared)); modal.append({'dominant_mode':i,'dry_frequency_rad_s':float(omega[i]),'mass_norm_fraction':float(squared[i]/squared.sum())})
    result={'scope':'synthetic fixed-duration moving FSI; successive differences are not exact errors',
            'steps':[c['steps'] for c in cases],'network_max_step_s':1.5625e-6,'accepted_network_steps':network_counts,
            'comparisons':comparisons,'dry_mode_projections':modal,'maximum_pressure_residual_pa':max_pressure,
            'maximum_combined_volume_error_m3':max_total,'maximum_source_residual_m3':max_source,
            'maximum_source_integral_error_m3':max_integral,'ledger_checks_passed':True,
            'iterative_runner_reproduces_prior_eight_step_result':True}
    output.write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
