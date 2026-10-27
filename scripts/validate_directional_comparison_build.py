#!/usr/bin/env python3
"""Capture bounded offline compatibility checks for directional comparisons."""
import argparse
import json
import shutil
import time
from pathlib import Path

import validate_synthetic_shunt as common


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    paths=[Path('docs/circuit-directional-comparison-plan.md'),Path('scripts/validate_directional_comparison_build.py'),
           Path('scripts/validate_synthetic_shunt.py'),Path('Cargo.toml'),Path('Cargo.lock'),
           Path('docs/openapi.json'),Path('docs/mcp-tools.json'),Path('examples/synthetic-circuit-http-manifest.json')]
    for crate in ('hemo-core','hemo-solver-0d','hemo-research','hemo-api','hemo-mcp'):
        paths += [p for p in (Path('crates')/crate).rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    commands=[]
    for version in ('1.88.0','1.99.0'):
        prefix=['cargo','+'+version]
        commands.extend([
            (f'solver-research-{version}',prefix+['test','-p','hemo-solver-0d','-p','hemo-research','--locked','--offline']),
            (f'http-directional-{version}',prefix+['test','-p','hemo-api','--test','http','directional_circuit_comparison','--locked','--offline']),
            (f'http-budget-{version}',prefix+['test','-p','hemo-api','--test','http','synthetic_comparison_rejects_invalid_and_over_budget_inputs','--locked','--offline']),
            (f'openapi-{version}',prefix+['test','-p','hemo-api','--test','openapi','--locked','--offline']),
            (f'mcp-directional-{version}',prefix+['test','-p','hemo-mcp','--test','mcp','directional_circuit_tool','--locked','--offline']),
            (f'mcp-stdio-{version}',prefix+['test','-p','hemo-mcp','--test','mcp','directional_circuit_stdio','--locked','--offline']),
            (f'mcp-catalog-{version}',prefix+['test','-p','hemo-mcp','--test','mcp','checked_in_catalog_matches_discovered_tools','--locked','--offline']),
            (f'clippy-{version}',prefix+['clippy','-p','hemo-solver-0d','-p','hemo-research','-p','hemo-api','-p','hemo-mcp','--all-targets','--locked','--offline','--','-D','warnings'])])
    commands.extend([('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-solver-0d/src/comparison.rs',
                                'crates/hemo-solver-0d/tests/comparison.rs','crates/hemo-research/src/lib.rs','crates/hemo-research/src/wire.rs',
                                'crates/hemo-research/tests/bundle.rs','crates/hemo-api/tests/http.rs','crates/hemo-mcp/tests/mcp.rs']),
                     ('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline'])])
    checks={}
    for name,cmd in commands:
        row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);checks[name]=row
        print(json.dumps({'check':name,'exit_code':row['exit_code'],'resource_passed':row['resource_passed']}),flush=True)
        if row['exit_code']!=0 or not row['resource_passed']:break
    assert all(common.sha(p)==h for p,h in hashes.items())
    passed=len(checks)==len(commands) and all(r['exit_code']==0 and r['resource_passed'] for r in checks.values())
    result={'schema':'directional-comparison-build-checks-v1','passed':passed,'checks':checks,'source_sha256':hashes,'wall_s':time.monotonic()-start}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n')
    return passed


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
