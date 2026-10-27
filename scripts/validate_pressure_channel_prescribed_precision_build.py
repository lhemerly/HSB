#!/usr/bin/env python3
"""Source-bound two-toolchain validation for the prescribed-pressure diagnostic."""
import argparse,json,shutil,time
from pathlib import Path
import validate_synthetic_shunt as common

def main(out):
 start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False)
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-exchange-prescribed-precision-plan.md','scripts/validate_pressure_channel_prescribed_precision_build.py','scripts/validate_synthetic_shunt.py')]
 for name in ('hemo-core','hemo-solver-3d'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  q=out/'sources'/p;q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,q)
 commands=[]
 for version in ('1.88.0','1.99.0'):
  commands.extend([(f'tests-{version}',['cargo','+'+version,'test','-p','hemo-solver-3d','--lib','--test','pressure_channel','--locked','--offline']),
   (f'clippy-{version}',['cargo','+'+version,'clippy','-p','hemo-solver-3d','--all-targets','--features','gpu','--locked','--offline','--','-D','warnings'])])
 commands.append(('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-solver-3d/examples/pressure_channel_prescribed_precision.rs']))
 rows=[]
 for name,cmd in commands:
  row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),deadline);row['name']=name;row['passed']=row['exit_code']==0 and row['resource_passed'];rows.append(row);print(json.dumps({'name':name,'passed':row['passed']}),flush=True)
 checks={'commands':all(x['passed'] for x in rows),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
 result={'schema':'pressure-channel-prescribed-precision-build-v1','passed':all(checks.values()),'checks':checks,'commands':rows,'source_sha256':hashes,'wall_s':time.monotonic()-start,'clinical_acceptance':False};(out/'results.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
