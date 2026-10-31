#!/usr/bin/env python3
"""Check active-cycle solid/fluid and discrete-network auditors against corruptions."""
import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 2:
        raise SystemExit('usage: test_active_matching_cycle_audits.py TRACE_JSON')
    data = json.loads(Path(sys.argv[1]).read_bytes())
    assert data['schema'] == 'active-matching-cycle-synthetic-v1'
    root_scripts = Path(__file__).parent
    auditors = {'physics':root_scripts/'audit_hyperelastic_objective_active_cycle.py',
                'solid':root_scripts/'audit_active_fsi_solid.py',
                'network':root_scripts/'audit_objective_network_replay.py'}
    with tempfile.TemporaryDirectory(prefix='heart-active-cycle-guards-') as directory:
        root=Path(directory)
        for case in ('physics_valid','network_valid','solid_valid','tension','force','fluid_velocity','compartment','vessel','duration','solid_mass'):
            sample=copy.deepcopy(data);row=sample['observations'][0]
            if case=='tension': row['solid_tension_pa'][0] += 0.1
            elif case=='force': row['solid_active_force'][0][2] += 1e-6
            elif case=='fluid_velocity': row['fluid_velocity'][0][0] += 1e-3
            elif case=='compartment': row['compartment_volumes_m3'][0] += 1e-12
            elif case=='vessel': row['vessel_cells'][3][0] += 1e-11
            elif case=='duration': row['accepted_network_advance']['accepted_step_durations_seconds'][0] *= 1.5
            elif case=='solid_mass': sample['solid_mass_kg'][0] += 1e-8
            target=('network' if case in ('network_valid','vessel','duration') else
                    'solid' if case in ('solid_valid','solid_mass') else 'physics')
            path=root/f'{case}.json';path.write_text(json.dumps(sample))
            result=subprocess.run([sys.executable,str(auditors[target]),str(path),str(root/f'{case}-report.json')],
                                  capture_output=True,text=True,check=False)
            if case.endswith('_valid'): assert result.returncode==0,result.stderr
            else: assert result.returncode!=0 and 'AssertionError' in result.stderr,(case,result.stderr)
            print(case,'accepted' if case.endswith('_valid') else 'rejected')


if __name__ == '__main__': main()
