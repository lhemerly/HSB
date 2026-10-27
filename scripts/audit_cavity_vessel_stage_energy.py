#!/usr/bin/env python3
"""Audit stage vessel storage, port work and combined accounting."""
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import time

ROOT=Path('data/cavity-vessel-stage-energy-v1')
TRAJECTORY=ROOT/'trajectory.json'
REPORT=Path('docs/evidence/cavity-vessel-stage-energy-audit.json')
PRIOR=Path('data/cavity-stage-kinetic-v1/trajectory.json')
PRIOR_AUDIT=Path('docs/evidence/cavity-stage-kinetic-audit.json')
CMD=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example','cavity_vessel_stage_energy_fixture']
CW=1.3*.4/(1e6*.7); CAP=[3.5e-7,7.5e-7]


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def storage(state):
    cells=state['cells']
    if len(cells)!=128: raise ValueError('invalid vessel cell count')
    elastic=kinetic=0.
    for c in cells:
        a,q=c['area'],c['flow']
        if not math.isfinite(a) or not math.isfinite(q) or a<=0: raise ValueError('invalid vessel cell')
        x=math.sqrt(a/9e-6)-1
        elastic+=(.01/128)*9e-6*(.3*(2*x+x*x)+100*(x*x+2*x*x*x/3))
        kinetic+=(.01/128)*.5*1060*q*q/a
    return elastic,kinetic


def audit(data,old):
    if (data['duration'],data['outer_step'],data['inner_step'],data['compliances'])!=(.08,.0025,.000125,CAP):
        raise ValueError('fixed configuration mismatch')
    if len(data['records'])!=32 or len(old['records'])!=32: raise ValueError('incomplete trajectory')
    if {k:v for k,v in data['initial'].items() if k!='cells'}!=old['initial']:
        raise ValueError('initial state differs from frozen stage trajectory')
    prior=data['initial'];init_total=prior['total_volume'];old_v=storage(prior)
    totals={k:0. for k in ('circuit_source','cavity_source','circuit_resistor','port_resistor',
        'vessel_viscous','vessel_boundary_pressure','vessel_boundary_kinetic','vessel_residual',
        'circuit_residual','cavity_residual','cavity_resistor','wall_numerical','combined_left','combined_right')}
    errors={k:0. for k in ('energy_reconstruction_j','port_pressure_j','port_kinetic_j','vessel_residual_j',
        'wall_energy_j','circuit_energy_j','combined_identity_j','volume_m3','clock_s')}
    for i,(entry,previous) in enumerate(zip(data['records'],old['records'],strict=True),1):
        state=entry['state'];stage=entry['stage'];v=entry['vessel_energy'];w=entry['cavity_energy']
        if {k:x for k,x in state.items() if k!='cells'}!=previous['state'] or stage!=previous['stage']:
            raise ValueError('physical or existing stage fields changed')
        if not all(math.isfinite(x) for x in [*v.values(),*w.values(),*stage.values()]): raise ValueError('nonfinite report')
        new_v=storage(state)
        errors['energy_reconstruction_j']=max(errors['energy_reconstruction_j'],abs(v['initial_elastic']-old_v[0]),abs(v['initial_kinetic']-old_v[1]),
            abs(v['final_elastic']-new_v[0]),abs(v['final_kinetic']-new_v[1]))
        errors['port_pressure_j']=max(errors['port_pressure_j'],abs(v['boundary_pressure']-stage['vessel_pressure_work']))
        errors['port_kinetic_j']=max(errors['port_kinetic_j'],abs(v['boundary_kinetic']-stage['vessel_kinetic_work']))
        if v['viscous']<0. or stage['circuit_resistor_loss']<0. or stage['port_resistor_loss']<0.:
            raise ValueError('negative dissipative work')
        vessel_delta=(new_v[0]-old_v[0])+(new_v[1]-old_v[1])
        vessel_res=vessel_delta+v['viscous']+v['boundary_pressure']+v['boundary_kinetic']
        errors['vessel_residual_j']=max(errors['vessel_residual_j'],abs(vessel_res-v['residual']))
        p=state['pressures'];pold=prior['pressures']
        circuit_delta=.5*sum(c*(a*a-b*b) for c,a,b in zip(CAP,p,pold,strict=True))
        circuit_res=circuit_delta-(stage['source_work']+stage['compartment_port_work']-stage['circuit_resistor_loss'])
        wall_delta=.5*CW*(state['cavity_pressure']**2-prior['cavity_pressure']**2)
        errors['wall_energy_j']=max(errors['wall_energy_j'],abs(wall_delta-w['change']))
        errors['circuit_energy_j']=max(errors['circuit_energy_j'],abs(circuit_res))
        lhs=(vessel_delta+circuit_delta+wall_delta+stage['circuit_resistor_loss']+stage['port_resistor_loss']+
             v['viscous']+v['boundary_kinetic']+w['resistor']+w['numerical'])
        rhs=stage['source_work']+stage['cavity_endpoint_source_work']+circuit_res+v['residual']-w['residual']
        errors['combined_identity_j']=max(errors['combined_identity_j'],abs(lhs-rhs))
        errors['volume_m3']=max(errors['volume_m3'],abs(state['total_volume']-init_total),abs(stage['volume_error']))
        errors['clock_s']=max(errors['clock_s'],abs(state['time']-i*.0025),abs(state['time']-state['network_time']))
        for key,value in [('circuit_source',stage['source_work']),('cavity_source',stage['cavity_endpoint_source_work']),
            ('circuit_resistor',stage['circuit_resistor_loss']),('port_resistor',stage['port_resistor_loss']),
            ('vessel_viscous',v['viscous']),('vessel_boundary_pressure',v['boundary_pressure']),
            ('vessel_boundary_kinetic',v['boundary_kinetic']),('vessel_residual',v['residual']),
            ('circuit_residual',circuit_res),('cavity_residual',w['residual']),('cavity_resistor',w['resistor']),
            ('wall_numerical',w['numerical']),('combined_left',lhs),('combined_right',rhs)]: totals[key]+=value
        prior=state;old_v=new_v
    passed=(errors['energy_reconstruction_j']<1e-15 and errors['port_pressure_j']<1e-16 and errors['port_kinetic_j']<1e-16
        and errors['vessel_residual_j']<1e-15 and errors['wall_energy_j']<1e-15 and errors['circuit_energy_j']<1e-15
        and errors['combined_identity_j']<1e-15 and errors['volume_m3']<1e-12 and errors['clock_s']<1e-12)
    return {'passed':passed,'prior_stage_and_physical_fields_identical':True,'maximum_errors':errors,'totals_j':totals}


def main():
    ROOT.mkdir(parents=True,exist_ok=True);start=time.monotonic()
    proc=subprocess.run(CMD,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False)
    TRAJECTORY.write_bytes(proc.stdout);(ROOT/'stderr.log').write_bytes(proc.stderr)
    report={'schema':'hemo-cavity-vessel-stage-energy-audit-v1','command':CMD,'exit_code':proc.returncode,
        'trajectory_sha256':sha(TRAJECTORY),'fixture_sha256':sha('crates/hemo-coupling/examples/cavity_vessel_stage_energy_fixture.rs'),
        'plan_sha256':sha('docs/cavity-vessel-stage-energy-plan.md'),'script_sha256':sha(__file__),
        'prior_audit_sha256':sha(PRIOR_AUDIT),'prior_trajectory_sha256':sha(PRIOR),
        'process_wall_s_including_cargo':time.monotonic()-start,'child_max_rss_kib_including_cargo':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        'scope':'synthetic staged 0D/1D/quasi-static wall; signed numerical residual is not proven dissipation'}
    try:
        if proc.returncode: raise ValueError('fixture failed; see stderr')
        prior=json.loads(PRIOR_AUDIT.read_text())
        if not prior['passed'] or prior['trajectory_sha256']!=sha(PRIOR): raise ValueError('prior trajectory checksum mismatch')
        report.update(audit(json.loads(proc.stdout),json.loads(PRIOR.read_text())))
    except (ValueError,KeyError,TypeError,IndexError) as e:
        report.update({'passed':False,'audit_error':str(e)})
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2));return 0 if report['passed'] else 1


if __name__=='__main__':raise SystemExit(main())
