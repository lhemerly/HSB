#!/usr/bin/env python3
"""Compare stress forms on corresponding nodes; independently audit all shear histories."""
import json,sys
from pathlib import Path
import numpy as np
from audit_tetra_p2_wall_history import audit
from audit_tetra_p2_fsi_cardiac_startup import initial_flow_audit

def main():
    cases,reference,out=map(Path,sys.argv[1:4]);old=json.loads(reference.read_text());new=json.loads((cases/'case-10.json').read_text())
    if new['topology']['mode']!='replacement-cauchy' or old['topology']['mode']!='replacement-balanced':raise ValueError('form fixture modes')
    if new['initial']['viscous_form']!='symmetric_gradient' or old['initial'].get('viscous_form','vector_laplacian')!='vector_laplacian':raise ValueError('form metadata')
    if abs(new['final']['time_s']-old['final']['time_s'])>1e-12 or len(new['steps'])!=10 or len(old['steps'])!=10:raise ValueError('duration or steps')
    a=new['initial'];b=old['initial']
    for k in ('cells','cell_nodes','reference_vertices','traction_faces','reference_circuit_volumes_m3'):
        if a[k]!=b[k]:raise ValueError('reference mismatch '+k)
    def diff(x,y):
        x=np.asarray(x);y=np.asarray(y)
        if x.shape!=y.shape or not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError('invalid comparison field')
        return {'maximum_absolute':float(np.max(np.abs(x-y))),'relative_l2_to_vector':float(np.linalg.norm(x-y)/np.linalg.norm(y)) if np.linalg.norm(y)>0 else None}
    initial={k:diff(a[k],b[k]) for k in ('vertices','velocity','pressure','initial_solid_displacement_m')}
    fields={k:diff(new['final'][k],old['final'][k]) for k in ('fluid_velocity_m_s','fluid_pressure_pa','solid_displacement_m','circuit_pressures_pa')}
    histories=[audit(cases/f'case-{n}.json',None) for n in (10,20,40,80)]
    result={'checks_passed':True,'comparison_scope':'same reference geometry and circuit; corresponding nodes are on independently deformed meshes; differences are not accuracy estimates','initial_corresponding_nodes':initial,'final_corresponding_nodes':fields,'initial_port_flow_cauchy_m3_s':initial_flow_audit(a,8),'initial_port_flow_vector_m3_s':initial_flow_audit(b,8),'histories':histories}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
