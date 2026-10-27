#!/usr/bin/env python3
"""Bounded two-toolchain checks for local circuit sensitivity."""
import argparse
import json
import shutil
import time
from pathlib import Path

import validate_synthetic_shunt as common


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    paths=[Path(p) for p in ('Cargo.toml','Cargo.lock','docs/circuit-sensitivity-plan.md',
        'examples/synthetic-circuit-manifest.json','examples/synthetic-circuit-sensitivity.json',
        'scripts/validate_circuit_sensitivity_build.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-research'):
        paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        prefix=['cargo','+'+version]
        commands.append(('test-'+version,prefix+['test','-p','hemo-research','-p','hemo-solver-0d','--locked','--offline']))
        commands.append(('clippy-'+version,prefix+['clippy','-p','hemo-research','-p','hemo-solver-0d','--all-targets','--locked','--offline','--','-D','warnings']))
    commands.append(('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-research/src/sensitivity.rs',
                              'crates/hemo-research/src/lib.rs','crates/hemo-research/src/main.rs','crates/hemo-research/tests/sensitivity.rs']))
    commands.append(('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline']))
    rows={}
    for name,cmd in commands:
        row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);rows[name]=row
        print(json.dumps({'check':name,'exit_code':row['exit_code'],'resource_passed':row['resource_passed']}),flush=True)
        if row['exit_code']!=0 or not row['resource_passed']:break
    passed=len(rows)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in rows.values()) and all(common.sha(p)==h for p,h in hashes.items())
    result={'schema':'circuit-sensitivity-build-v1','passed':passed,'checks':rows,'source_sha256':hashes,'wall_s':time.monotonic()-start}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');return passed


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
