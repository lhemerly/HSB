#!/usr/bin/env python3
"""Cross-process synthetic checkpoint restart and frozen-history comparison."""
import argparse,json,shutil,struct,time
from pathlib import Path
import validate_synthetic_shunt as common
ROOT=Path('data/direct-flow-validation');BASE=ROOT/'pressure-reservoir-holdout-v3';REF=ROOT/'pressure-reservoir-holdout-reference-v1/results.json'
def main(out):
 start=time.monotonic();out.mkdir(parents=True,exist_ok=False);baseline=json.loads((BASE/'results.json').read_text());old=next(x for x in baseline['rows'] if x['name']=='holdout-24-492')
 if not baseline['passed'] or not old['passed'] or common.sha(REF)!=baseline['reference_sha256']:raise RuntimeError('frozen baseline')
 prior=BASE/'holdout-24-492'
 if common.sha(prior/'report.json')!=old['report_sha256'] or common.sha(prior/'initial.f32')!=old['initial_sha256'] or common.sha(prior/'final.f32')!=old['final_sha256']:raise RuntimeError('baseline files')
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-reservoir-checkpoint-plan.md','docs/pressure-reservoir-checkpoint-staging-plan.md','scripts/validate_pressure_reservoir_checkpoint.py','scripts/validate_synthetic_shunt.py')]
 for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel','--example','pressure_reservoir_checkpoint_fixture','--locked','--offline'],out/'build.stdout',out/'build.stderr',start+1800)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
 exe=out/'fixture';shutil.copy2('target/release/examples/pressure_reservoir_checkpoint_fixture',exe);rows=[];issues=[]
 for mode in ('continuous','write','resume'):
  command=[str(exe),mode,str(out/mode)]
  if mode=='resume':command.append(str(out/'write/checkpoint.bin'))
  row=common.execute(command,out/(mode+'.stdout'),out/(mode+'.stderr'),start+1800);row['name']=mode;row['passed']=row['exit_code']==0 and row['resource_passed'];rows.append(row)
  print(json.dumps({'name':mode,'passed':row['passed'],'wall_s':row['wall_s']}),flush=True)
  if not row['passed']:issues.append('run '+mode);break
 checks={'runs':len(rows)==3 and all(x['passed'] for x in rows)};detail={}
 if checks['runs']:
  c=json.loads((out/'continuous/report.json').read_text());w=json.loads((out/'write/report.json').read_text());r=json.loads((out/'resume/report.json').read_text());frozen=json.loads((prior/'report.json').read_text());raw=(out/'write/checkpoint.bin').read_bytes()
  source_ref,source_abs=struct.unpack_from('<dd',raw,144);version,flags=struct.unpack_from('<II',raw,8);dims=struct.unpack_from('<III',raw,16);mode=struct.unpack_from('<I',raw,28)[0];steps=struct.unpack_from('<Q',raw,32)[0];count=struct.unpack_from('<Q',raw,160)[0]
  checks.update({'steps':c['final_step']==492 and w['initial_step']==0 and w['final_step']==246 and r['initial_step']==246 and r['final_step']==492,
   'history':w['records']+r['records']==c['records']==frozen['records'],'initial':common.sha(out/'continuous/initial.f32')==common.sha(out/'write/initial.f32')==old['initial_sha256'],
   'split_state':common.sha(out/'write/final.f32')==common.sha(out/'resume/initial.f32'),'final':common.sha(out/'continuous/final.f32')==common.sha(out/'resume/final.f32')==old['final_sha256'],
   'source_ledger':c['collision_source_reference_mass_kg']==r['collision_source_reference_mass_kg']==frozen['collision_source_reference_mass_kg'] and c['collision_source_accumulated_kg']==r['collision_source_accumulated_kg']==frozen['collision_source_accumulated_kg'],
   'envelope':raw[:8]==b'HEMORC01' and version==1 and flags==1 and dims==(24,24,24) and mode==1 and steps==246 and count==24**3*19 and len(raw)==168+count*4+32 and common.sha(out/'write/checkpoint.bin') is not None,
   'payload_checksum':__import__('hashlib').sha256(raw[:-32]).digest()==raw[-32:],
   'payload_populations':raw[168:-32]==(out/'write/final.f32').read_bytes(),
   'payload_ledger':source_ref==w['collision_source_reference_mass_kg'] and source_abs==w['collision_source_accumulated_kg']})
  detail={'checkpoint_bytes':len(raw),'checkpoint_sha256':common.sha(out/'write/checkpoint.bin'),'source_reference_mass_kg':source_ref,'source_accumulated_kg':source_abs,
    'continuous_final_sha256':common.sha(out/'continuous/final.f32'),'resumed_final_sha256':common.sha(out/'resume/final.f32')}
 checks.update({'sources_unchanged':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3})
 result={'schema':'pressure-reservoir-checkpoint-replay-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'runs':rows,'detail':detail,'source_sha256':hashes,
  'baseline_sha256':common.sha(BASE/'results.json'),'reference_sha256':common.sha(REF),'binary_sha256':common.sha(exe),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'detail':detail}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
