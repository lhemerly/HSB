#!/usr/bin/env python3
"""Audit stage port kinetic transport and compare frozen stage trajectory."""
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import time
from audit_cavity_stage_energy import audit as audit_pressure_work

ROOT=Path('data/cavity-stage-kinetic-v1')
TRAJECTORY=ROOT/'trajectory.json'
OUTPUT=Path('docs/evidence/cavity-stage-kinetic-audit.json')
PRIOR=Path('data/cavity-stage-energy-v1/trajectory.json')
PRIOR_AUDIT=Path('docs/evidence/cavity-stage-energy-audit.json')
CMD=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example','cavity_stage_kinetic_fixture']


def sha(path):
    with Path(path).open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()


def audit(data,old):
    pressure=audit_pressure_work(data)
    if not pressure['passed']: raise ValueError('prior stage pressure-work checks failed')
    if len(data['records'])!=32 or len(old['records'])!=32: raise ValueError('incomplete trajectory')
    if {k:v for k,v in data['initial'].items() if k!='ports'}!=old['initial']:
        raise ValueError('initial state differs from prior stage run')
    def kinetic(state):
        ports=state['ports']; values=[]
        if len(ports)!=2 or {p['node'] for p in ports}!={0,1}: raise ValueError('invalid ports')
        for p in ports:
            values.extend([p['vessel_pressure'],p['compartment_pressure'],p['outward_flow']])
        if not all(math.isfinite(x) for x in values): raise ValueError('nonfinite ports')
        result=0.
        for p in ports:
            q=p['outward_flow'];root=1+(p['vessel_pressure']-.3)/100.
            if root<=0: raise ValueError('invalid area')
            area=9e-6*root*root
            if abs(q-(p['vessel_pressure']-p['compartment_pressure'])/1e6)>1e-11:
                raise ValueError('port resistance mismatch')
            result+=.5*1060.*q**3/area**2
        return result
    previous=kinetic(data['initial']);endpoint_integral=0.;stage_integral=0.;total=0.;pressure_integral=0.;max_identity=0.
    positive=negative=0
    for entry,prior in zip(data['records'],old['records'],strict=True):
        state=entry['state'];stage=entry['stage'];oldstage=prior['stage']
        if {k:v for k,v in state.items() if k!='ports'}!=prior['state']:
            raise ValueError('physical state differs from prior stage run')
        if {k:v for k,v in stage.items() if k not in ('vessel_kinetic_work','vessel_total_work')}!=oldstage:
            raise ValueError('existing work fields differ from prior stage run')
        a=stage['vessel_kinetic_work'];b=stage['vessel_total_work'];p=stage['vessel_pressure_work']
        if not all(math.isfinite(x) for x in (a,b,p)): raise ValueError('nonfinite stage kinetic work')
        max_identity=max(max_identity,abs(b-(p+a)))
        stage_integral+=a;total+=b;pressure_integral+=p
        current=kinetic(state);endpoint_integral+=.5*.0025*(previous+current);previous=current
        positive+=sum(x['outward_flow']>0 for x in state['ports'])
        negative+=sum(x['outward_flow']<0 for x in state['ports'])
    passed=max_identity<1e-20 and positive>0 and negative>0
    return {'passed':passed,'previous_pressure_work_audit_passed':pressure['passed'],
        'previous_stage_fields_and_physical_states_bit_identical':True,'maximum_total_work_identity_error_j':max_identity,
        'stage_kinetic_outflow_j':stage_integral,'stage_static_pressure_outflow_j':pressure_integral,
        'stage_total_outflow_j':total,'endpoint_trapezoid_kinetic_outflow_j':endpoint_integral,
        'stage_minus_endpoint_kinetic_j':stage_integral-endpoint_integral,
        'positive_port_samples':positive,'negative_port_samples':negative}


def main():
    ROOT.mkdir(parents=True,exist_ok=True);start=time.monotonic()
    proc=subprocess.run(CMD,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False)
    TRAJECTORY.write_bytes(proc.stdout);(ROOT/'stderr.log').write_bytes(proc.stderr)
    report={'schema':'hemo-cavity-stage-kinetic-audit-v1','command':CMD,'exit_code':proc.returncode,
        'trajectory_sha256':sha(TRAJECTORY),'fixture_sha256':sha('crates/hemo-coupling/examples/cavity_stage_kinetic_fixture.rs'),
        'prior_stage_audit_sha256':sha(PRIOR_AUDIT),'prior_stage_trajectory_sha256':sha(PRIOR),
        'plan_sha256':sha('docs/cavity-stage-kinetic-plan.md'),'script_sha256':sha(__file__),
        'process_wall_s_including_cargo':time.monotonic()-start,
        'child_max_rss_kib_including_cargo':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        'scope':'stage port static and kinetic transport; not an internal 1D or complete coupled energy ledger'}
    try:
        if proc.returncode: raise ValueError('fixture failed; see stderr')
        prior=json.loads(PRIOR_AUDIT.read_text())
        if not prior['passed'] or prior['trajectory_sha256']!=sha(PRIOR): raise ValueError('prior stage trajectory checksum mismatch')
        report.update(audit(json.loads(proc.stdout),json.loads(PRIOR.read_text())))
    except (ValueError,KeyError,TypeError,IndexError) as e:
        report.update({'passed':False,'audit_error':str(e)})
    OUTPUT.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2));return 0 if report['passed'] else 1


if __name__=='__main__': raise SystemExit(main())
