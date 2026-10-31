#!/usr/bin/env python3
"""Compare bounded Aitken and fixed relaxation under identical tight FSI acceptance."""
import json,sys
from pathlib import Path
import numpy as np

TOL={'fluid_velocity_m_s':1e-7,'fluid_pressure_pa':1e-4,'solid_displacement_m':1e-15,'solid_velocity_m_s':1e-9,'circuit_pressures_pa':1e-8}
def maxdiff(a,b):
    a=np.asarray(a);b=np.asarray(b)
    if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError('comparison array')
    return float(np.max(abs(a-b)))
def main():
    current,reference,out=map(Path,sys.argv[1:4]);results=[];cases=[]
    for n in (10,20,40,80):
        a=json.loads((current/f'case-{n}.json').read_text());b=json.loads((reference/f'case-{n}.json').read_text());cases.append(a)
        if a['fsi_relaxation']!={'strategy':'aitken','initial':0.5,'minimum':0.1,'maximum':1.} or a['fsi_tolerances']!=b['fsi_tolerances'] or a['initial']!=b['initial'] or a['topology']!=b['topology'] or a['port_traction_offsets']!=b['port_traction_offsets'] or len(a['steps'])!=n:raise ValueError('case settings')
        for s in a['steps']:
            if s['fsi_displacement_residual_m']>1e-16 or s['fsi_endpoint_wall_velocity_mismatch_m_s']>1e-10 or s['fsi_aitken_updates']>s['fsi_relaxation_updates'] or s['fsi_relaxation_updates']!=s['fsi_iterations']-1 or (s['fsi_last_relaxation_factor'] is not None and not .1<=s['fsi_last_relaxation_factor']<=1.):raise ValueError('accepted coupling diagnostics')
        differences={k:maxdiff(a['final'][k],b['final'][k]) for k in TOL}
        if any(differences[k]>v for k,v in TOL.items()):raise ValueError('paired final difference exceeds tolerance '+str(differences))
        ai=[s['fsi_iterations'] for s in a['steps']];bi=[s['fsi_iterations'] for s in b['steps']]
        results.append({'steps':n,'final_maximum_differences':differences,'aitken_iterations_min':min(ai),'aitken_iterations_max':max(ai),'aitken_iterations_mean':float(np.mean(ai)),'fixed_iterations_min':min(bi),'fixed_iterations_max':max(bi),'fixed_iterations_mean':float(np.mean(bi)),'aitken_updates_total':sum(s['fsi_aitken_updates'] for s in a['steps']),'maximum_accepted_displacement_residual_m':max(s['fsi_displacement_residual_m'] for s in a['steps']),'maximum_wall_velocity_mismatch_m_s':max(s['fsi_endpoint_wall_velocity_mismatch_m_s'] for s in a['steps'])})
    refinement={}
    for k in TOL:
        ds=[maxdiff(x['final'][k],y['final'][k]) for x,y in zip(cases,cases[1:])]
        refinement[k]={'successive_max_abs':ds,'strictly_decreasing':all(x>y for x,y in zip(ds,ds[1:]))}
    result={'checks_passed':True,'comparison_tolerances':TOL,'cases':results,'refinement':refinement,'scope':'bounded Aitken vs fixed relaxation in the same synthetic tight-tolerance fixture; comparison is not exact error or clinical validation'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
