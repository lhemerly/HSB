#!/usr/bin/env python3
"""Two-toolchain bounded checks and identical preflight replays."""
import argparse
import json
import shutil
import time
from pathlib import Path

import validate_synthetic_shunt as common


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    run=Path('data/direct-flow-validation/pulsatile-pressure-v2');audit=Path('data/direct-flow-validation/pulsatile-pressure-audit-v2.json')
    previous=json.loads((run/'results.json').read_text());audited=json.loads(audit.read_text())
    if not previous['passed'] or not audited['passed'] or audited['results_sha256']!=common.sha(run/'results.json'):raise RuntimeError('campaign audit')
    paths=[Path(p) for p in ('Cargo.toml','Cargo.lock','docs/direct-flow-pulsatile-pressure-plan.md',
       'scripts/validate_pulsatile_pressure_build.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-3d'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        base=['cargo','+'+version]
        commands.extend([('cpu-test-'+version,base+['test','-p','hemo-solver-3d','--no-default-features','--locked','--offline']),
          ('gpu-test-'+version,base+['test','-p','hemo-solver-3d','--features','gpu','--locked','--offline']),
          ('clippy-'+version,base+['clippy','-p','hemo-solver-3d','--features','gpu','--example','pulsatile_pressure_cpu',
              '--example','pulsatile_pressure_vulkan','--locked','--offline','--','-D','warnings'])])
    commands.extend([('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-solver-3d/examples/pulsatile_pressure_cpu.rs',
          'crates/hemo-solver-3d/examples/pulsatile_pressure_vulkan.rs']),
       ('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline']),
       ('release',['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--features','gpu','--example','pulsatile_pressure_cpu',
          '--example','pulsatile_pressure_vulkan','--locked','--offline'])])
    checks={};space_ok=True
    for name,cmd in commands:
        if shutil.disk_usage(out).free<512*1024*1024:space_ok=False;break
        r=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);checks[name]=r
        print(json.dumps({'check':name,'exit_code':r['exit_code'],'resource_passed':r['resource_passed']}),flush=True)
        if r['exit_code'] or not r['resource_passed']:break
    replay={};binaries={}
    if len(checks)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in checks.values()):
        initial=Path('data/direct-flow-validation/pressure-boundary-v2/preflight/initial.f32')
        for kind in ('cpu','vulkan'):
            exe=out/('pulsatile-'+kind);shutil.copy2('target/release/examples/pulsatile_pressure_'+kind,exe);binaries[kind]=common.sha(exe)
            r=common.execute([str(exe),str(initial),'8','91','1',str(out/('replay-'+kind))],out/('replay-'+kind+'.stdout'),out/('replay-'+kind+'.stderr'),start+1800)
            files=('initial.f32','final.f32','pressure_schedule.f32')+(('ledger.f32',) if kind=='vulkan' else ())
            matches={p:common.sha(out/('replay-'+kind)/p)==common.sha(run/('preflight-'+kind)/p) for p in files} if r['exit_code']==0 else {}
            replay[kind]={'execution':r,'arrays':matches}
    passed=(space_ok and len(checks)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in checks.values())
       and set(replay)=={'cpu','vulkan'} and all(x['execution']['exit_code']==0 and x['execution']['resource_passed'] and x['arrays'] and all(x['arrays'].values()) for x in replay.values())
       and binaries==previous['binary_sha256'] and all(common.sha(p)==h for p,h in hashes.items()))
    result={'schema':'pulsatile-pressure-build-v1','passed':passed,'space_ok':space_ok,'checks':checks,'replay':replay,'binary_sha256':binaries,
       'source_sha256':hashes,'campaign_sha256':common.sha(run/'results.json'),'audit_sha256':common.sha(audit),'wall_s':time.monotonic()-start}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'passed':passed,'replay':{k:v['arrays'] for k,v in replay.items()}}),flush=True)
    return passed


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
