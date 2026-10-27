#!/usr/bin/env python3
"""Bounded two-toolchain checks and explicit Vulkan failure-path tests."""
import argparse
import json
import shutil
import time
from pathlib import Path

import validate_synthetic_shunt as common


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    campaign=Path('data/direct-flow-validation/pressure-channel-gpu-adapter-v3');audit=Path('data/direct-flow-validation/pressure-channel-gpu-audit-v4.json')
    result=json.loads((campaign/'results.json').read_text());checked=json.loads(audit.read_text())
    if not result['passed'] or not checked['passed'] or checked['results_sha256']!=common.sha(campaign/'results.json'):raise RuntimeError('campaign audit')
    paths=[Path(p) for p in ('Cargo.toml','Cargo.lock','docs/pressure-channel-vulkan-adapter-plan.md',
        'scripts/validate_pressure_channel_gpu_build.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-3d'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        base=['cargo','+'+version]
        commands.extend([('cpu-test-'+version,base+['test','-p','hemo-solver-3d','--no-default-features','--locked','--offline']),
          ('gpu-test-'+version,base+['test','-p','hemo-solver-3d','--features','gpu','--locked','--offline']),
          ('hardware-'+version,base+['test','-p','hemo-solver-3d','--features','gpu','--test','pressure_channel_gpu','--locked','--offline','--','--ignored','--test-threads=1']),
          ('device-loss-'+version,base+['test','-p','hemo-solver-3d','--features','gpu','--lib','pressure_channel::gpu::tests','--locked','--offline','--','--ignored','--test-threads=1']),
          ('clippy-'+version,base+['clippy','-p','hemo-solver-3d','--features','gpu','--lib','--test','pressure_channel_gpu',
             '--example','pressure_channel_gpu_replay','--locked','--offline','--','-D','warnings'])])
    commands.extend([('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-solver-3d/src/pressure_channel.rs',
       'crates/hemo-solver-3d/src/pressure_channel/gpu.rs','crates/hemo-solver-3d/tests/pressure_channel_gpu.rs','crates/hemo-solver-3d/examples/pressure_channel_gpu_replay.rs']),
       ('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline']),
       ('release',['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--features','gpu','--example','pressure_channel_gpu_replay','--locked','--offline'])])
    checks={};space_ok=True
    for name,cmd in commands:
        if shutil.disk_usage(out).free<512*1024*1024:space_ok=False;break
        r=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);checks[name]=r
        print(json.dumps({'check':name,'exit_code':r['exit_code'],'resource_passed':r['resource_passed']}),flush=True)
        if r['exit_code'] or not r['resource_passed']:break
    replay={};binary=None
    if len(checks)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in checks.values()):
        exe=out/'pressure-channel-gpu';shutil.copy2('target/release/examples/pressure_channel_gpu_replay',exe);binary=common.sha(exe)
        cmd=[str(exe),str(campaign/'noncubic-input/initial.f32'),str(campaign/'noncubic-one.f32'),'8','6','5',str(.2/91),'1','vulkan',str(out/'replay')]
        rr=common.execute(cmd,out/'replay.stdout',out/'replay.stderr',start+1800)
        matches={f:common.sha(out/'replay'/f)==common.sha(campaign/'noncubic-vulkan-1'/f) for f in ('initial.f32','schedule.f32','final.f32')} if rr['exit_code']==0 else {}
        replay={'execution':rr,'arrays':matches}
    passed=(space_ok and len(checks)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in checks.values())
      and bool(replay.get('arrays')) and replay['execution']['exit_code']==0 and replay['execution']['resource_passed'] and all(replay['arrays'].values())
      and binary==result['binary_sha256'] and all(common.sha(p)==h for p,h in hashes.items()))
    output={'schema':'pressure-channel-gpu-build-v1','passed':passed,'space_ok':space_ok,'checks':checks,'replay':replay,'source_sha256':hashes,
       'binary_sha256':binary,'campaign_sha256':common.sha(campaign/'results.json'),'audit_sha256':common.sha(audit),'wall_s':time.monotonic()-start}
    (out/'results.json').write_text(json.dumps(output,indent=2)+'\n');print(json.dumps({'passed':passed,'replay':replay.get('arrays')}),flush=True)
    return passed


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
