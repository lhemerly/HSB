#!/usr/bin/env python3
"""Compare a tighter FSI fixed-point tolerance to pinned standard-tolerance runs."""
import json,sys
from pathlib import Path
import numpy as np

FIELDS=('fluid_velocity_m_s','fluid_pressure_pa','solid_displacement_m','solid_velocity_m_s','circuit_pressures_pa')
def maxdiff(a,b):
    a=np.asarray(a);b=np.asarray(b)
    if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError('invalid comparison field')
    return float(np.max(np.abs(a-b)))

def main():
    tight,reference,standard_path,out=map(Path,sys.argv[1:5]);ns=(10,20,40,80)
    cases=[json.loads((tight/f'case-{n}.json').read_text()) for n in ns];old=[json.loads((reference/f'case-{n}.json').read_text()) for n in ns];standard=json.loads(standard_path.read_text())
    expected={'absolute_displacement_m':1e-16,'relative_displacement':0.,'wall_velocity_m_s':1e-10,'profile':'tight'}
    for n,c,r in zip(ns,cases,old):
        if len(c['steps'])!=n or c['fsi_tolerances']!=expected or c['initial']!=r['initial'] or c['topology']!=r['topology'] or c['port_traction_offsets']!=r['port_traction_offsets']:raise ValueError('input or tolerance mismatch')
        for row in c['steps']:
            if row['fsi_displacement_residual_m']>expected['absolute_displacement_m'] or row['fsi_endpoint_wall_velocity_mismatch_m_s']>expected['wall_velocity_m_s']:raise ValueError('tight FSI acceptance')
    if standard['fsi_tolerances']!={'absolute_displacement_m':1e-13,'relative_displacement':1e-6,'wall_velocity_m_s':1e-7,'profile':'standard'}:raise ValueError('standard tolerance')
    for k in ('initial','final','usage','topology','port_traction_offsets'):
        if standard[k]!=old[-1][k]:raise ValueError('standard regression '+k)
    for x,y in zip(standard['steps'],old[-1]['steps']):
        if any(x[k]!=v for k,v in y.items()):raise ValueError('standard step regression')
    differences={};paired={}
    for field in FIELDS:
        tv=[c['final'][field] for c in cases];sv=[c['final'][field] for c in old]
        td=[maxdiff(a,b) for a,b in zip(tv,tv[1:])];sd=[maxdiff(a,b) for a,b in zip(sv,sv[1:])]
        differences[field]={'tight_successive_max_abs':td,'standard_successive_max_abs':sd,'tight_strictly_decreasing':all(a>b for a,b in zip(td,td[1:])),'standard_strictly_decreasing':all(a>b for a,b in zip(sd,sd[1:]))}
        paired[field]=[maxdiff(a,b) for a,b in zip(tv,sv)]
    def stats(c):
        rows=c['steps'];return {'minimum_iterations':min(r['fsi_iterations'] for r in rows),'maximum_iterations':max(r['fsi_iterations'] for r in rows),'maximum_displacement_residual_m':max(r['fsi_displacement_residual_m'] for r in rows),'maximum_wall_velocity_mismatch_m_s':max(r['fsi_endpoint_wall_velocity_mismatch_m_s'] for r in rows),'maximum_algebraic_residual':max(r['fluid_relative_algebraic_residual'] for r in rows)}
    result={'checks_passed':True,'steps':list(ns),'tight_80_step_stats':stats(cases[-1]),'standard_80_step_stats':stats(standard),'successive_differences':differences,'paired_final_differences':paired,'scope':'same synthetic initial state and fluid solver; FSI fixed-point and interface-velocity tolerance perturbation, not exact errors or clinical validation'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
