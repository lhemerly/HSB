#!/usr/bin/env python3
"""Bind checkpoint tests and build checks to exact local source."""
import argparse,json,shutil,time
from pathlib import Path
import validate_synthetic_shunt as common

def main(out):
 start=time.monotonic();out.mkdir(parents=True,exist_ok=False);paths=[Path(x) for x in ('Cargo.toml','Cargo.lock','HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','docs/pressure-reservoir-checkpoint-plan.md','docs/pressure-reservoir-checkpoint-staging-plan.md','scripts/validate_pressure_reservoir_checkpoint_build.py','scripts/validate_synthetic_shunt.py')]
 for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
 commands=[]
 for toolchain in ('1.88.0','1.99.0'):
  commands.extend([(f'tests-{toolchain}',['cargo','+'+toolchain,'test','-p','hemo-coupling','--features','pressure-channel','--lib','--test','pressure_reservoir','--test','pressure_reservoir_checkpoint','--locked','--offline']),
   (f'clippy-{toolchain}',['cargo','+'+toolchain,'clippy','-p','hemo-coupling','--all-targets','--features','pressure-channel','--locked','--offline','--','-D','warnings'])])
 commands.extend([('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline']),
  ('default-tree',['cargo','+1.99.0','tree','-p','hemo-coupling','--no-default-features','-e','normal','--locked','--offline']),
  ('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-coupling/src/pressure_reservoir.rs','crates/hemo-coupling/tests/pressure_reservoir.rs','crates/hemo-coupling/src/pressure_reservoir/checkpoint.rs','crates/hemo-coupling/tests/pressure_reservoir_checkpoint.rs','crates/hemo-coupling/examples/pressure_reservoir_checkpoint_fixture.rs'])])
 rows=[]
 for name,cmd in commands:
  row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);row['name']=name;row['passed']=row['exit_code']==0 and row['resource_passed'];rows.append(row);print(json.dumps({'name':name,'passed':row['passed']}),flush=True)
 tree=(out/'default-tree.stdout').read_text();checks={'commands':all(x['passed'] for x in rows),'no_default_3d':all(x not in tree for x in ('hemo-solver-3d','wgpu','sha2')),
  'sources_unchanged':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
 result={'schema':'pressure-reservoir-checkpoint-build-v1','passed':all(checks.values()),'checks':checks,'commands':rows,'source_sha256':hashes,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
