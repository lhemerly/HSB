#!/usr/bin/env python3
"""Independently reconstruct circuit energies and stage work identities."""
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import time

ROOT=Path('data/cavity-stage-energy-v1')
OUTPUT=Path('docs/evidence/cavity-stage-energy-audit.json')
TRAJECTORY=ROOT/'trajectory.json'
CMD=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example','cavity_stage_energy_fixture']


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def audit(data):
    if (data['duration'],data['outer_step'],data['inner_step'],data['compartment_unstressed'],data['compliances']) != (.08,.0025,.000125,1e-4,[3.5e-7,7.5e-7]):
        raise ValueError('fixed configuration mismatch')
    if len(data['records'])!=32: raise ValueError('incomplete trajectory')
    cap=data['compliances'];previous=data['initial'];initial_volume=previous['total_volume']
    if abs(previous['time'])>1e-12 or abs(previous['cavity_pressure']-.1)>1e-9 or any(abs(a-b)>1e-9 for a,b in zip(previous['pressures'],[.069,.531],strict=True)):
        raise ValueError('invalid initial state')
    totals={k:0. for k in ('source_work','circuit_resistor_loss','port_resistor_loss','vessel_pressure_work','compartment_port_work','cavity_endpoint_source_work')}
    errors={'circuit_energy_j':0.,'port_decomposition_j':0.,'source_volume_m3':0.,'total_volume_m3':0.,'pressure_pa':0.,'clock_s':0.}
    stages=[]
    def storage(state):
        if len(state['pressures'])!=2 or len(state['volumes'])!=2: raise ValueError('state dimensions')
        vals=[state['time'],state['network_time'],state['cavity_pressure'],state['cavity_volume'],state['total_volume'],*state['pressures'],*state['volumes']]
        if not all(math.isfinite(x) for x in vals): raise ValueError('nonfinite state')
        errors['pressure_pa']=max(errors['pressure_pa'],*(abs(p-(v-1e-4)/c) for p,v,c in zip(state['pressures'],state['volumes'],cap,strict=True)))
        errors['total_volume_m3']=max(errors['total_volume_m3'],abs(state['total_volume']-initial_volume))
        errors['clock_s']=max(errors['clock_s'],abs(state['time']-state['network_time']))
        return .5*sum(c*p*p for p,c in zip(state['pressures'],cap,strict=True))
    previous_energy=storage(previous)
    for i,entry in enumerate(data['records'],1):
        state=entry['state'];s=entry['stage']
        if not all(math.isfinite(v) for v in s.values()): raise ValueError('nonfinite stage data')
        new_energy=storage(state)
        if s['source_work']>=0. or s['circuit_resistor_loss']<0. or s['port_resistor_loss']<0.:
            raise ValueError('unexpected passive work sign')
        if s['network_steps']<1 or s['network_attempts']<s['network_steps'] or s['total_network_steps']<s['network_steps'] or s['total_network_attempts']<s['network_attempts']:
            raise ValueError('invalid work counts')
        errors['circuit_energy_j']=max(errors['circuit_energy_j'],abs((new_energy-previous_energy)-(s['source_work']+s['compartment_port_work']-s['circuit_resistor_loss'])))
        errors['port_decomposition_j']=max(errors['port_decomposition_j'],abs(s['vessel_pressure_work']-s['compartment_port_work']-s['port_resistor_loss']))
        errors['source_volume_m3']=max(errors['source_volume_m3'],abs(s['source_volume']+state['cavity_volume']-previous['cavity_volume']))
        errors['total_volume_m3']=max(errors['total_volume_m3'],abs(s['volume_error']))
        errors['pressure_pa']=max(errors['pressure_pa'],abs(s['source_pressure']-state['pressures'][1]))
        errors['clock_s']=max(errors['clock_s'],abs(state['time']-i*.0025))
        for k in totals: totals[k]+=s[k]
        stages.append({'time_s':state['time'],'circuit_energy_change_j':new_energy-previous_energy,
            'stage_energy_closure_j':(new_energy-previous_energy)-(s['source_work']+s['compartment_port_work']-s['circuit_resistor_loss'])})
        previous,previous_energy=state,new_energy
    passed=(errors['circuit_energy_j']<1e-15 and errors['port_decomposition_j']<1e-16 and
            errors['source_volume_m3']<1e-12 and errors['total_volume_m3']<1e-12 and
            errors['pressure_pa']<1e-9 and errors['clock_s']<1e-12)
    return {'passed':passed,'maximum_errors':errors,'totals_j':totals,
            'source_stage_vs_endpoint_difference_j':totals['source_work']+totals['cavity_endpoint_source_work'],
            'step_checks':stages}


def main():
    ROOT.mkdir(parents=True,exist_ok=True);start=time.monotonic()
    proc=subprocess.run(CMD,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False)
    TRAJECTORY.write_bytes(proc.stdout);(ROOT/'stderr.log').write_bytes(proc.stderr)
    report={'schema':'hemo-cavity-stage-energy-audit-v1','command':CMD,'exit_code':proc.returncode,
        'trajectory_sha256':sha(TRAJECTORY),'fixture_sha256':sha('crates/hemo-coupling/examples/cavity_stage_energy_fixture.rs'),
        'plan_sha256':sha('docs/cavity-stage-energy-plan.md'),'script_sha256':sha(__file__),
        'process_wall_s_including_cargo':time.monotonic()-start,
        'child_max_rss_kib_including_cargo':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        'scope':'0D/port static pressure work at accepted 0D/1D stages; not a full network energy ledger'}
    try:
        if proc.returncode: raise ValueError('fixture execution failed; see stderr')
        report.update(audit(json.loads(proc.stdout)))
    except (ValueError,KeyError,TypeError,IndexError) as e:
        report.update({'passed':False,'audit_error':str(e)})
    OUTPUT.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2));return 0 if report['passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
