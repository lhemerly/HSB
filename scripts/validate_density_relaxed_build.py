#!/usr/bin/env python3
"""Two-toolchain checks and original-case replay for the research initializer."""
import argparse
import json
import shutil
import time
from pathlib import Path

import validate_synthetic_shunt as common

OLD=Path('data/direct-flow-validation/density-relaxed-init-v2')
AUDIT=Path('data/direct-flow-validation/density-relaxed-init-audit-v2.json')
ORIGINAL=Path('data/direct-flow-validation/beltrami-v1/beltrami-8-23-cpu/initial.f32')


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    previous=json.loads((OLD/'results.json').read_text());audit=json.loads(AUDIT.read_text())
    if not previous['completed'] or not audit['passed'] or audit['results_sha256']!=common.sha(OLD/'results.json'):raise RuntimeError('previous audit')
    paths=[Path('docs/density-relaxed-lattice-initializer-plan.md'),Path('docs/density-relaxed-holdout-plan.md'),
           Path('scripts/validate_density_relaxed_build.py'),Path('scripts/validate_synthetic_shunt.py'),
           Path('Cargo.toml'),Path('Cargo.lock')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        prefix=['cargo','+'+version]
        commands += [(f'test-{version}',prefix+['test','-p','hemo-solver-3d','--features','gpu','--locked','--offline']),
                     (f'clippy-{version}',prefix+['clippy','-p','hemo-solver-3d','--example','density_relaxed_seed','--locked','--offline','--','-D','warnings'])]
    commands += [('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-solver-3d/examples/density_relaxed_seed.rs']),
                 ('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline']),
                 ('release',['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','density_relaxed_seed','--locked','--offline'])]
    checks={}
    for name,cmd in commands:
        row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);checks[name]=row
        print(json.dumps({'check':name,'exit_code':row['exit_code'],'resource_passed':row['resource_passed']}),flush=True)
        if row['exit_code']!=0 or not row['resource_passed']:break
    replay={};binary_sha=None
    if len(checks)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in checks.values()):
        exe=out/'seed-executable';shutil.copy2('target/release/examples/density_relaxed_seed',exe);binary_sha=common.sha(exe)
        cmd=[str(exe),str(ORIGINAL),'8','23','128',str(out/'replay')]
        run=common.execute(cmd,out/'replay.stdout',out/'replay.stderr',start+1800)
        replay={'execution':run,'arrays':{name:common.sha(out/'replay'/name)==common.sha(OLD/'seed-8-23-full'/name) for name in ('initial.f32','final.f64','halfway.f64')}}
    assert all(common.sha(p)==h for p,h in hashes.items())
    passed=len(checks)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in checks.values()) and bool(replay) and replay['execution']['exit_code']==0 and replay['execution']['resource_passed'] and all(replay['arrays'].values())
    result={'schema':'density-relaxed-build-checks-v1','passed':passed,'checks':checks,'replay':replay,
            'source_sha256':hashes,'previous_results_sha256':common.sha(OLD/'results.json'),'previous_audit_sha256':common.sha(AUDIT),
            'binary_sha256':binary_sha,'wall_s':time.monotonic()-start}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps({'passed':passed,'replay':replay.get('arrays')}),flush=True)
    return passed


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
