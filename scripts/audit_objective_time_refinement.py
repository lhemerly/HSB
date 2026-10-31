#!/usr/bin/env python3
"""Compare completed objective-cycle traces at shared physical times."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv) < 4:
        raise SystemExit('usage: audit_objective_time_refinement.py OUTPUT_JSON COARSE_JSON FINE_JSON [FINER_JSON ...]')
    files=[Path(p) for p in sys.argv[2:]]; raw=[p.read_bytes() for p in files]; data=[json.loads(b) for b in raw]
    assert all(d['steps']==len(d['observations']) for d in data)
    assert len({d['period_s'] for d in data})==1
    assert len({d['objective_step_velocity_tolerance_m_s'] for d in data})==1
    assert len({d.get('fsi_displacement_tolerance_m', 1e-14) for d in data})==1
    for key in ['initial_solid_displacement','initial_solid_velocity','initial_fluid_velocity','initial_fluid_vertices','initial_compartment_volumes_m3']:
        assert all(d[key]==data[0][key] for d in data[1:])
    fields=['port_pressures_pa','compartment_volumes_m3','solid_displacement','solid_velocity','fluid_velocity','interface_wall_velocity']
    comparisons=[]
    for coarse,fine in zip(data,data[1:]):
        nc,nf=coarse['steps'],fine['steps']; assert nf>nc and nf%nc==0
        factor=nf//nc; output={}
        for field in fields:
            a=np.asarray([r[field] for r in coarse['observations']]); b=np.asarray([fine['observations'][(i+1)*factor-1][field] for i in range(nc)])
            delta=float(np.max(np.abs(a-b))); scale=float(max(np.max(np.abs(a)),np.max(np.abs(b))))
            output[field]={'maximum_shared_time_absolute_difference':delta,'shared_time_maximum_absolute_magnitude':scale,
                           'maximum_difference_over_magnitude':delta/scale if scale else None,
                           'endpoint_maximum_absolute_difference':float(np.max(np.abs(a[-1]-b[-1])))}
        assert all(abs(coarse['observations'][i]['time_s']-fine['observations'][(i+1)*factor-1]['time_s'])<1e-13 for i in range(nc))
        comparisons.append({'coarse_steps':nc,'fine_steps':nf,'fields':output})
    result={'inputs':[{'filename':p.name,'sha256':hashlib.sha256(b).hexdigest(),'steps':d['steps']} for p,b,d in zip(files,raw,data)],
      'objective_step_velocity_tolerance_m_s':data[0]['objective_step_velocity_tolerance_m_s'],
      'fsi_displacement_tolerance_m':data[0].get('fsi_displacement_tolerance_m', 1e-14),'comparisons':comparisons,
      'scope':'Shared-time discrete trajectory comparison only; no extrapolated exact solution, convergence order, anatomical or clinical validation.'}
    Path(sys.argv[1]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print('shared-time objective cycle comparison completed')


if __name__=='__main__':main()
