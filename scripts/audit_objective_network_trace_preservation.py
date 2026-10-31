#!/usr/bin/env python3
"""Check that adding accepted network statistics preserved physical observations."""
import hashlib
import json
import sys
from pathlib import Path


def main():
    if len(sys.argv) != 4:
        raise SystemExit('usage: audit_objective_network_trace_preservation.py NEW_JSON PREVIOUS_JSON OUTPUT_JSON')
    paths=[Path(p) for p in sys.argv[1:3]];raw=[p.read_bytes() for p in paths];a,b=[json.loads(x) for x in raw]
    assert a['steps']==b['steps'] and len(a['observations'])==len(b['observations'])==a['steps']
    for key in ('initial_solid_displacement','initial_solid_velocity','initial_fluid_velocity','initial_fluid_vertices',
                'initial_compartment_volumes_m3','fsi_displacement_tolerance_m','objective_step_velocity_tolerance_m_s'):
        assert a[key]==b[key]
    for x,y in zip(a['observations'],b['observations']):
        assert {k:v for k,v in x.items() if k!='accepted_network_advance'}=={k:v for k,v in y.items() if k!='accepted_network_advance'}
    out={'inputs':[{'filename':p.name,'sha256':hashlib.sha256(r).hexdigest()} for p,r in zip(paths,raw)],
         'steps':a['steps'],'physical_observations_equal':True,
         'scope':'Exact observation comparison for this recorded fixture configuration.'}
    Path(sys.argv[3]).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print('objective cycle physical observations match exactly')


if __name__ == '__main__':main()
