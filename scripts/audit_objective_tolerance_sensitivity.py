#!/usr/bin/env python3
"""Compare completed same-step objective cycles with different FSI residual limits."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv) != 4:
        raise SystemExit('usage: audit_objective_tolerance_sensitivity.py FIRST_JSON SECOND_JSON OUTPUT_JSON')
    paths = [Path(p) for p in sys.argv[1:3]]; raw = [p.read_bytes() for p in paths]; a, b = [json.loads(x) for x in raw]
    assert a['steps'] == b['steps'] == len(a['observations']) == len(b['observations'])
    assert a['period_s'] == b['period_s'] and a['objective_step_velocity_tolerance_m_s'] == b['objective_step_velocity_tolerance_m_s']
    assert a['fsi_displacement_tolerance_m'] != b['fsi_displacement_tolerance_m']
    for key in ('initial_solid_displacement','initial_solid_velocity','initial_fluid_velocity','initial_fluid_vertices','initial_compartment_volumes_m3'):
        assert a[key] == b[key]
    results = {}
    for key in ('port_pressures_pa','compartment_volumes_m3','solid_displacement','solid_velocity','fluid_velocity','interface_wall_velocity'):
        x = np.asarray([r[key] for r in a['observations']]); y = np.asarray([r[key] for r in b['observations']])
        error = float(np.max(np.abs(x-y))); scale = float(max(np.max(np.abs(x)), np.max(np.abs(y))))
        results[key] = {'maximum_absolute_difference':error, 'maximum_sampled_magnitude':scale,
                        'difference_over_magnitude':error/scale if scale else None}
    assert all(abs(x['time_s']-y['time_s'])<1e-13 for x,y in zip(a['observations'],b['observations']))
    out = {'inputs':[{'filename':p.name,'sha256':hashlib.sha256(r).hexdigest(),'displacement_tolerance_m':d['fsi_displacement_tolerance_m']} for p,r,d in zip(paths,raw,(a,b))],
           'steps':a['steps'],'objective_step_velocity_tolerance_m_s':a['objective_step_velocity_tolerance_m_s'],
           'fields':results,'scope':'Fixed time-grid tolerance sensitivity, not an error bound or independent ground truth.'}
    Path(sys.argv[3]).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print('fixed-grid tolerance comparison completed')


if __name__ == '__main__':
    main()
