#!/usr/bin/env python3
"""Record two-toolchain CPU checks and a frozen pressure-plane replay."""
import argparse
import json
import shutil
import time
from pathlib import Path

import validate_synthetic_shunt as common


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    campaign=Path('data/direct-flow-validation/pressure-boundary-v2');audit=Path('data/direct-flow-validation/pressure-boundary-audit-v2.json')
    previous=json.loads((campaign/'results.json').read_text());checked=json.loads(audit.read_text())
    if not previous['passed'] or not checked['passed'] or checked['results_sha256']!=common.sha(campaign/'results.json'):raise RuntimeError('campaign audit')
    paths=[Path(p) for p in ('Cargo.toml','Cargo.lock','docs/direct-flow-pressure-boundary-plan.md',
        'scripts/validate_pressure_boundary_build.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-3d'):
        paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        prefix=['cargo','+'+version]
        commands.extend([('test-'+version,prefix+['test','-p','hemo-solver-3d','--no-default-features','--locked','--offline']),
          ('clippy-'+version,prefix+['clippy','-p','hemo-solver-3d','--example','pressure_boundary_cpu','--locked','--offline','--','-D','warnings'])])
    commands.extend([('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-solver-3d/examples/pressure_boundary_cpu.rs']),
       ('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline']),
       ('release',['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','pressure_boundary_cpu','--locked','--offline'])])
    rows={};space_ok=True
    for name,cmd in commands:
        if shutil.disk_usage(out).free<512*1024*1024:space_ok=False;break
        row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);rows[name]=row
        print(json.dumps({'check':name,'exit_code':row['exit_code'],'resource_passed':row['resource_passed']}),flush=True)
        if row['exit_code'] or not row['resource_passed']:break
    replay={};binary=None;invalid={}
    if len(rows)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in rows.values()):
        exe=out/'pressure-boundary';shutil.copy2('target/release/examples/pressure_boundary_cpu',exe);binary=common.sha(exe)
        rr=common.execute([str(exe),'8','91','physical',str(out/'replay')],out/'replay.stdout',out/'replay.stderr',start+1800)
        replay={'execution':rr,'arrays':{name:common.sha(out/'replay'/name)==common.sha(campaign/'channel-8-91'/name) for name in ('initial.f32','final.f32')}}
        bad=common.execute([str(exe),'8','123','physical',str(out/'invalid')],out/'invalid.stdout',out/'invalid.stderr',start+1800)
        invalid={'execution':bad,'rejected_without_output':bad['exit_code']!=0 and not (out/'invalid').exists()}
    passed=(space_ok and len(rows)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in rows.values())
        and bool(replay) and replay['execution']['exit_code']==0 and replay['execution']['resource_passed'] and all(replay['arrays'].values())
        and binary==previous['binary_sha256'] and invalid.get('rejected_without_output',False)
        and all(common.sha(p)==h for p,h in hashes.items()))
    result={'schema':'pressure-boundary-build-v1','passed':passed,'space_ok':space_ok,'checks':rows,'replay':replay,'invalid':invalid,
       'source_sha256':hashes,'binary_sha256':binary,'campaign_sha256':common.sha(campaign/'results.json'),'audit_sha256':common.sha(audit),
       'wall_s':time.monotonic()-start,'gpu_tested':False}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'passed':passed,'replay':replay.get('arrays')}),flush=True)
    return passed


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
