#!/usr/bin/env python3
"""Compare matched synthetic stationary Stokes and Navier-Stokes starts."""
import json
import sys
from pathlib import Path
import numpy as np
from audit_tetra_p2_fsi_cardiac_startup import initial_flow_audit


def metrics(a,b):
    a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float)
    if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError('nonfinite or mismatched fields')
    delta=a-b
    return {'max_abs':float(np.max(np.abs(delta))),'relative_l2_to_stokes':float(np.linalg.norm(delta)/max(np.linalg.norm(b),1e-300))}


def main():
    stokes,navier,output=map(Path,sys.argv[1:4]);cases=[]
    for n in (10,20,40,80):
        a=json.loads((navier/f'case-{n}.json').read_text());b=json.loads((stokes/f'case-{n}.json').read_text())
        if a['topology']['mode']!='replacement-nonlinear' or b['topology']['mode']!='replacement-flow' or len(a['steps'])!=n or len(b['steps'])!=n:
            raise ValueError('incorrect comparison cases')
        if {k:v for k,v in a['topology'].items() if k!='mode'}!={k:v for k,v in b['topology'].items() if k!='mode'}:
            raise ValueError('topology differs')
        for k in ('reference_vertices','cells','solid_vertices','solid_cells','circuit_volumes_m3','circuit_pressure_pa','body_force'):
            if not np.array_equal(np.asarray(a['initial'][k]),np.asarray(b['initial'][k])):raise ValueError(f'unmatched input {k}')
        if abs(a['final']['time_s']-b['final']['time_s'])>1e-13:raise ValueError('duration mismatch')
        initial={k:metrics(a['initial'][k],b['initial'][k]) for k in ('vertices','velocity','pressure','initial_solid_displacement_m')}
        final={k:metrics(a['final'][k],b['final'][k]) for k in ('fluid_velocity_m_s','fluid_pressure_pa','solid_displacement_m','solid_velocity_m_s','circuit_pressures_pa')}
        ns_flow=initial_flow_audit(a['initial'],12);stokes_flow=initial_flow_audit(b['initial'],12)
        if ns_flow[1]<=0. or stokes_flow[1]<=0.:raise ValueError('unexpected flow direction')
        cases.append({'steps':n,'initial_fields':initial,'final_fields':final,'initial_port_flows_navier_stokes_m3_s':ns_flow,
                      'initial_port_flows_stokes_m3_s':stokes_flow,'relative_outlet_flow_difference':(ns_flow[1]-stokes_flow[1])/stokes_flow[1]})
    if not all(c['initial_fields']['velocity']['max_abs']>1e-8 for c in cases):raise ValueError('convection comparison did not exercise distinct velocity')
    result={'scope':'matched synthetic Stokes and Navier-Stokes runs; nodal fields use corresponding nodes on slightly different deformed meshes, not spatially interpolated; no general accuracy or clinical claim',
            'checks_passed':True,'cases':cases}
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':main()
