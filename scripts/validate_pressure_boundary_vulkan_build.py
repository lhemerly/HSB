#!/usr/bin/env python3
"""Bounded CPU/GPU two-toolchain checks and hardware preflight replay."""
import argparse
import json
import shutil
import time
from pathlib import Path

import validate_synthetic_shunt as common


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    campaign=Path('data/direct-flow-validation/pressure-boundary-vulkan-v3');audit=Path('data/direct-flow-validation/pressure-boundary-vulkan-audit-v2.json')
    previous=json.loads((campaign/'results.json').read_text());checked=json.loads(audit.read_text())
    if not previous['passed'] or not checked['passed'] or checked['results_sha256']!=common.sha(campaign/'results.json'):raise RuntimeError('campaign audit')
    paths=[Path(p) for p in ('Cargo.toml','Cargo.lock','docs/direct-flow-pressure-boundary-vulkan-plan.md',
       'scripts/validate_pressure_boundary_vulkan_build.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-3d'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        prefix=['cargo','+'+version]
        commands.extend([('cpu-test-'+version,prefix+['test','-p','hemo-solver-3d','--no-default-features','--locked','--offline']),
          ('gpu-test-'+version,prefix+['test','-p','hemo-solver-3d','--features','gpu','--locked','--offline']),
          ('gpu-clippy-'+version,prefix+['clippy','-p','hemo-solver-3d','--features','gpu','--example','pressure_boundary_vulkan','--locked','--offline','--','-D','warnings'])])
    commands.extend([('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-solver-3d/examples/pressure_boundary_vulkan.rs']),
       ('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline']),
       ('release',['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--features','gpu','--example','pressure_boundary_vulkan','--locked','--offline'])])
    rows={};space_ok=True
    for name,cmd in commands:
        if shutil.disk_usage(out).free<512*1024*1024:space_ok=False;break
        row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);rows[name]=row
        print(json.dumps({'check':name,'exit_code':row['exit_code'],'resource_passed':row['resource_passed']}),flush=True)
        if row['exit_code'] or not row['resource_passed']:break
    replay={};binary=None
    if len(rows)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in rows.values()):
        exe=out/'pressure-boundary-vulkan';shutil.copy2('target/release/examples/pressure_boundary_vulkan',exe);binary=common.sha(exe)
        input_path=Path('data/direct-flow-validation/pressure-boundary-v2/preflight/initial.f32')
        run=common.execute([str(exe),str(input_path),'8','91','1',str(out/'replay')],out/'replay.stdout',out/'replay.stderr',start+1800)
        replay={'execution':run,'arrays':{name:common.sha(out/'replay'/name)==common.sha(campaign/'preflight'/name) for name in ('initial.f32','final.f32','ledger.f32')} if run['exit_code']==0 else {}}
    passed=(space_ok and len(rows)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in rows.values())
        and bool(replay.get('arrays')) and replay['execution']['exit_code']==0 and replay['execution']['resource_passed'] and all(replay['arrays'].values())
        and binary==previous['binary_sha256'] and all(common.sha(p)==h for p,h in hashes.items()))
    result={'schema':'pressure-boundary-vulkan-build-v1','passed':passed,'space_ok':space_ok,'checks':rows,'replay':replay,
       'source_sha256':hashes,'binary_sha256':binary,'campaign_sha256':common.sha(campaign/'results.json'),'audit_sha256':common.sha(audit),'wall_s':time.monotonic()-start}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'passed':passed,'replay':replay.get('arrays')}),flush=True)
    return passed


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
