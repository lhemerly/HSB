#!/usr/bin/env python3
"""Audit the algebraic decomposition of frozen vessel-energy residuals."""
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import time
from audit_cavity_vessel_stage_energy import storage

ROOT=Path('data/vessel-energy-decomposition-v1')
TRAJECTORY=ROOT/'trajectory.json'
REPORT=Path('docs/evidence/vessel-energy-decomposition-audit.json')
PRIOR=Path('data/cavity-vessel-stage-energy-v1/trajectory.json')
PRIOR_AUDIT=Path('docs/evidence/cavity-vessel-stage-energy-audit.json')
CMD=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example','vessel_energy_decomposition_fixture']
TERMS=['chain','flux_boundary','friction','boundary_correction','increment_reconstruction','storage_gap']


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def audit(data,old):
    if len(data['records'])!=32 or len(old['records'])!=32: raise ValueError('incomplete run')
    for k in ('duration','outer_step','inner_step','compliances','initial'):
        if data[k]!=old[k]: raise ValueError('prior configuration or initial state differs')
    totals={k:0. for k in TERMS+['cell_energy_change','vessel_residual','reconstruction_error']}
    max_errors={k:0. for k in ('energy_reconstruction_j','storage_gap_j','residual_sum_j','reported_reconstruction_error_j')}
    previous=storage(data['initial'])
    for entry,prior in zip(data['records'],old['records'],strict=True):
        if {k:v for k,v in entry.items() if k!='decomposition'}!=prior:
            raise ValueError('frozen physical or stage-energy data differ')
        d=entry['decomposition'];v=entry['vessel_energy'];state=entry['state']
        if set(d)!=set(TERMS+['cell_energy_change','reconstruction_error']) or not all(math.isfinite(x) for x in d.values()):
            raise ValueError('invalid decomposition fields')
        now=storage(state);delta=(now[0]-previous[0])+(now[1]-previous[1])
        max_errors['energy_reconstruction_j']=max(max_errors['energy_reconstruction_j'],abs(v['initial_elastic']-previous[0]),abs(v['initial_kinetic']-previous[1]),abs(v['final_elastic']-now[0]),abs(v['final_kinetic']-now[1]))
        max_errors['storage_gap_j']=max(max_errors['storage_gap_j'],abs(d['storage_gap']-(delta-d['cell_energy_change'])))
        reconstructed=sum(d[k] for k in TERMS)
        err=v['residual']-reconstructed
        max_errors['residual_sum_j']=max(max_errors['residual_sum_j'],abs(err))
        max_errors['reported_reconstruction_error_j']=max(max_errors['reported_reconstruction_error_j'],abs(err-d['reconstruction_error']))
        for k in TERMS+['cell_energy_change','reconstruction_error']: totals[k]+=d[k]
        totals['vessel_residual']+=v['residual'];previous=now
    return {'passed':all(v<1e-15 for v in max_errors.values()),'prior_physical_and_stage_fields_bit_identical':True,
        'maximum_errors':max_errors,'totals_j':totals,
        'scope_note':'algebraic partition only; per-stage components are not independently replayed by this audit'}


def main():
    ROOT.mkdir(parents=True,exist_ok=True);start=time.monotonic()
    proc=subprocess.run(CMD,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False)
    TRAJECTORY.write_bytes(proc.stdout);(ROOT/'stderr.log').write_bytes(proc.stderr)
    report={'schema':'hemo-vessel-energy-decomposition-audit-v1','command':CMD,'exit_code':proc.returncode,
        'trajectory_sha256':sha(TRAJECTORY),'fixture_sha256':sha('crates/hemo-coupling/examples/vessel_energy_decomposition_fixture.rs'),
        'plan_sha256':sha('docs/vessel-energy-residual-decomposition-plan.md'),'script_sha256':sha(__file__),
        'prior_audit_sha256':sha(PRIOR_AUDIT),'prior_trajectory_sha256':sha(PRIOR),
        'process_wall_s_including_cargo':time.monotonic()-start,'child_max_rss_kib_including_cargo':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        'scope':'synthetic signed 1D numerical energy decomposition; not general FSI or clinical validation'}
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
