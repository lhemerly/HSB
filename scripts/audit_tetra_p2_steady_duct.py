#!/usr/bin/env python3
"""Independently audit exact steady P2 Stokes duct exports."""
import json
import sys
from pathlib import Path
import numpy as np
from audit_tetra_p2_duct import audit,flow_reference


def main():
    directory,output=map(Path,sys.argv[1:3]);cases=[]
    q321,q481=map(flow_reference,(321,481))
    for n in (2,3,4):
        d=json.loads((directory/f'case-{n}.json').read_text())
        if d['schema']!='tetra-p2-steady-duct-v1' or d['n']!=n or not d.get('steady') or d['time_s']!=0. or 'dt' in d:
            raise ValueError('invalid steady export')
        if d['rho']!=1. or d['mu']!=0.1 or d['pressure_gradient']!=0.2:
            raise ValueError('incorrect fixture constants')
        if np.max(np.abs(d['initial_velocity']))!=0. or np.max(np.abs(d['body_force']))!=0. or np.max(np.abs(d['boundary_velocity']))!=0.:
            raise ValueError('fixture is not zero-initialized with stationary walls')
        faces=d['boundary_faces'];expected=[i for i,f in enumerate(faces) if abs(f['normal'][0])>0.99]
        if d['traction_faces']!=expected:raise ValueError('traction faces mismatch')
        for i,t in zip(expected,d['traction']):
            if np.max(np.abs(np.asarray(t)-([0.2,0.,0.] if faces[i]['normal'][0]<0 else [0.,0.,0.])))>1e-14:
                raise ValueError('traction mismatch')
        low=audit(d,8);high=audit(d,12)
        p0=0.2*(1.-np.asarray(d['vertices'])[:,0]);pn=float(np.linalg.norm(np.asarray(d['pressure'])-p0)/np.linalg.norm(p0))
        qerr=abs(high['outlet_flow_m3_s']-q481)/q481
        cases.append({'n':n,'audit':high,'quadrature_difference':max(abs(low[k]-high[k]) for k in low),
                      'pressure_nodal_relative':pn,'flow_relative_to_481':qerr,'diagnostics':d['diagnostics']})
    flow=[x['flow_relative_to_481'] for x in cases]
    checks={'series_321_481':abs(q321-q481)/q481<=1e-7,'flow_refines':flow[2]<flow[1]<flow[0],
        'finest_flow':flow[2]<0.1,'finest_pressure_nodal':cases[2]['pressure_nodal_relative']<0.1,
        'uncondensed_momentum':all(x['audit']['relative_uncondensed_momentum']<=1e-9 for x in cases),
        'returned_reactions':all(x['audit']['maximum_reported_reaction_error_n']<=1e-11 for x in cases),
        'weak_divergence':all(x['audit']['maximum_weak_divergence_m3_s']<=1e-10 for x in cases),
        'net_flux':all(abs(x['audit']['net_flux_m3_s'])<=1e-10 for x in cases),
        'quadrature':all(x['quadrature_difference']<=1e-8 for x in cases)}
    result={'scope':'synthetic steady square duct; not anatomy, nonlinear flow, full-cycle or clinical validation',
        'checks':checks,'checks_passed':all(checks.values()),'reference_flow_m3_s':q481,
        'series_relative_difference':abs(q321-q481)/q481,'cases':cases}
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    if not result['checks_passed']:raise ValueError('steady duct acceptance checks failed')


if __name__=='__main__':main()
