#!/usr/bin/env python3
"""Two-toolchain checks and exact nonuniform pressure-adapter replay."""
import argparse
import json
import shutil
import time
from pathlib import Path

import validate_synthetic_shunt as common


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    campaign=Path('data/direct-flow-validation/pressure-channel-adapter-v2');audit=Path('data/direct-flow-validation/pressure-channel-audit-v2.json')
    result=json.loads((campaign/'results.json').read_text());checked=json.loads(audit.read_text())
    if not result['passed'] or not checked['passed'] or checked['results_sha256']!=common.sha(campaign/'results.json'):raise RuntimeError('campaign audit')
    paths=[Path(p) for p in ('Cargo.toml','Cargo.lock','docs/pressure-channel-adapter-plan.md',
       'scripts/validate_pressure_channel_build.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-3d'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        base=['cargo','+'+version]
        commands.extend([('cpu-test-'+version,base+['test','-p','hemo-solver-3d','--no-default-features','--locked','--offline']),
          ('gpu-test-'+version,base+['test','-p','hemo-solver-3d','--features','gpu','--locked','--offline']),
          ('clippy-'+version,base+['clippy','-p','hemo-solver-3d','--features','gpu','--lib','--example','pressure_channel_replay',
              '--test','pressure_channel','--locked','--offline','--','-D','warnings'])])
    commands.extend([('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-solver-3d/src/pressure_channel.rs',
       'crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/tests/pressure_channel.rs','crates/hemo-solver-3d/examples/pressure_channel_replay.rs']),
       ('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline']),
       ('release',['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','pressure_channel_replay','--locked','--offline'])])
    rows={};space_ok=True
    for name,cmd in commands:
        if shutil.disk_usage(out).free<512*1024*1024:space_ok=False;break
        row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);rows[name]=row
        print(json.dumps({'check':name,'exit_code':row['exit_code'],'resource_passed':row['resource_passed']}),flush=True)
        if row['exit_code'] or not row['resource_passed']:break
    replay={};binary=None
    if len(rows)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in rows.values()):
        exe=out/'pressure-channel';shutil.copy2('target/release/examples/pressure_channel_replay',exe);binary=common.sha(exe)
        source=Path('data/direct-flow-validation/pulsatile-pressure-v2/preflight-cpu')
        cmd=[str(exe),str(source/'initial.f32'),str(source/'pressure_schedule.f32'),'8','91','1',str(out/'replay')]
        rr=common.execute(cmd,out/'replay.stdout',out/'replay.stderr',start+1800)
        matches={p:common.sha(out/'replay'/p)==common.sha(campaign/'preflight'/p) for p in ('initial.f32','final.f32','pressure_schedule.f32')} if rr['exit_code']==0 else {}
        replay={'execution':rr,'arrays':matches}
    passed=(space_ok and len(rows)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in rows.values())
       and bool(replay.get('arrays')) and replay['execution']['exit_code']==0 and replay['execution']['resource_passed'] and all(replay['arrays'].values())
       and binary==result['binary_sha256'] and all(common.sha(p)==h for p,h in hashes.items()))
    output={'schema':'pressure-channel-build-v1','passed':passed,'space_ok':space_ok,'checks':rows,'replay':replay,
       'source_sha256':hashes,'binary_sha256':binary,'campaign_sha256':common.sha(campaign/'results.json'),'audit_sha256':common.sha(audit),'wall_s':time.monotonic()-start}
    (out/'results.json').write_text(json.dumps(output,indent=2)+'\n');print(json.dumps({'passed':passed,'replay':replay.get('arrays')}),flush=True)
    return passed


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
