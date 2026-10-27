#!/usr/bin/env python3
"""Record bounded two-toolchain checks for the adaptive initializer prototype."""
import argparse
import json
import shutil
import struct
import time
from pathlib import Path

import validate_synthetic_shunt as common

RUN=Path('data/direct-flow-validation/adaptive-lattice-init-v2')
AUDIT=Path('data/direct-flow-validation/adaptive-lattice-init-audit-v1.json')
ORIG=Path('data/direct-flow-validation/density-relaxed-init-v2')
SEED=Path('data/direct-flow-validation/beltrami-v1/beltrami-8-23-cpu/initial.f32')


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    result=json.loads((RUN/'results.json').read_text());audit=json.loads(AUDIT.read_text());contract=json.loads((RUN/'contract.json').read_text())
    if not result['completed'] or not audit['passed'] or audit['results_sha256']!=common.sha(RUN/'results.json') or result['contract_sha256']!=common.sha(RUN/'contract.json'):raise RuntimeError('campaign audit')
    paths=[Path('docs/adaptive-lattice-initializer-plan.md'),Path('scripts/validate_adaptive_lattice_build.py'),Path('scripts/validate_synthetic_shunt.py'),Path('Cargo.toml'),Path('Cargo.lock')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        pre=['cargo','+'+version]
        commands += [(f'test-{version}',pre+['test','-p','hemo-solver-3d','--no-default-features','--locked','--offline']),
                     (f'clippy-{version}',pre+['clippy','-p','hemo-solver-3d','--example','density_relaxed_seed','--locked','--offline','--','-D','warnings'])]
    commands += [('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-solver-3d/examples/density_relaxed_seed.rs']),
                 ('release',['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--example','density_relaxed_seed','--locked','--offline'])]
    checks={};space_ok=True
    for name,cmd in commands:
        if shutil.disk_usage(out).free < 512*1024*1024:
            space_ok=False;break
        row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);checks[name]=row
        print(json.dumps({'check':name,'exit_code':row['exit_code'],'resource_passed':row['resource_passed']}),flush=True)
        if row['exit_code']!=0 or not row['resource_passed']:break
    replay={};fallback={};binary_sha=None
    if len(checks)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in checks.values()):
        exe=out/'seed-executable';shutil.copy2('target/release/examples/density_relaxed_seed',exe);binary_sha=common.sha(exe)
        run=common.execute([str(exe),str(SEED),'8','23','128',str(out/'replay')],out/'replay.stdout',out/'replay.stderr',start+1800)
        replay={'execution':run,'arrays':{name:common.sha(out/'replay'/name)==common.sha(ORIG/'seed-8-23-full'/name) for name in ('initial.f32','final.f64','halfway.f64')}}
        # Tiny positive values deliberately make the normalized change
        # indeterminate; this tests control flow, not a physical lattice.
        tiny=out/'tiny-seed.f32';tiny.write_bytes(struct.pack('<f',1e-30)*(8*8*8*19))
        jobs={}
        for mode in ('adaptive','fixed'):
            cmd=[str(exe),str(tiny),'8','23','128',str(out/('tiny-'+mode)),'0.05']
            if mode=='adaptive':cmd.append('adaptive')
            jobs[mode]=common.execute(cmd,out/('tiny-'+mode+'.stdout'),out/('tiny-'+mode+'.stderr'),start+1800)
        details=json.loads((out/'tiny-adaptive/report.json').read_text())
        fallback={'jobs':jobs,'input_sha256':common.sha(tiny),'reason':details['stop_reason'],
            'iterations':details['iterations_completed'],'all_ratios_indeterminate':all(x['ratio'] is None for x in details['checkpoint_ratios']),
            'arrays_equal':{name:common.sha(out/'tiny-adaptive'/name)==common.sha(out/'tiny-fixed'/name) for name in ('initial.f32','final.f64')}}
    assert all(common.sha(p)==h for p,h in hashes.items())
    passed=space_ok and len(checks)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in checks.values()) and bool(replay) and replay['execution']['exit_code']==0 and replay['execution']['resource_passed'] and all(replay['arrays'].values()) and binary_sha==contract['seed_binary_sha256'] and bool(fallback) and fallback['reason']=='fixed_fallback' and fallback['iterations']==128 and fallback['all_ratios_indeterminate'] and all(fallback['arrays_equal'].values()) and all(r['exit_code']==0 and r['resource_passed'] for r in fallback['jobs'].values())
    data={'schema':'adaptive-lattice-build-checks-v1','passed':passed,'space_ok':space_ok,'checks':checks,'replay':replay,'fallback':fallback,'source_sha256':hashes,
          'binary_sha256':binary_sha,'campaign_results_sha256':common.sha(RUN/'results.json'),'campaign_audit_sha256':common.sha(AUDIT),'wall_s':time.monotonic()-start}
    (out/'results.json').write_text(json.dumps(data,indent=2)+'\n')
    print(json.dumps({'passed':passed,'space_ok':space_ok,'replay':replay.get('arrays')}),flush=True)
    return passed


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
