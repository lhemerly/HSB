#!/usr/bin/env python3
"""Capture bounded compatibility checks for directional circuit transfers."""
import argparse
import json
import shutil
import time
from pathlib import Path

import validate_synthetic_shunt as common


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    paths=[Path('docs/circuit-directional-transfers-plan.md'),Path('scripts/validate_directional_build.py'),
           Path('scripts/validate_synthetic_shunt.py'),Path('Cargo.toml'),Path('Cargo.lock')]
    for crate in ('hemo-core','hemo-solver-0d'):
        paths += [p for p in (Path('crates')/crate).rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        commands.append((f'test-{version}',['cargo','+'+version,'test','-p','hemo-solver-0d','--locked','--offline']))
        commands.append((f'clippy-{version}',['cargo','+'+version,'clippy','-p','hemo-solver-0d','--all-targets','--locked','--offline','--','-D','warnings']))
    commands += [('format',['rustfmt','+1.99.0','--edition','2024','--check',
                  'crates/hemo-solver-0d/src/circuit.rs','crates/hemo-solver-0d/tests/directional_transfers.rs',
                  'crates/hemo-solver-0d/examples/directional_transfer_fixture.rs']),
                 ('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline'])]
    checks={}
    for name,cmd in commands:
        row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800)
        checks[name]=row
        print(json.dumps({'check':name,'exit_code':row['exit_code'],'resource_passed':row['resource_passed']}),flush=True)
    assert all(common.sha(p)==h for p,h in hashes.items())
    passed=all(r['exit_code']==0 and r['resource_passed'] for r in checks.values())
    result={'schema':'directional-transfers-build-checks-v1','passed':passed,'checks':checks,'source_sha256':hashes,
            'wall_s':time.monotonic()-start}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    return passed


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
