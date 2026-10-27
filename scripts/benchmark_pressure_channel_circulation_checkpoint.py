#!/usr/bin/env python3
"""Separate-process replay for the synthetic 3D/0D/1D checkpoint."""
import argparse,json,shutil,time
from pathlib import Path
import validate_synthetic_shunt as common
ROOT=Path('data/direct-flow-validation');BASE=ROOT/'pressure-channel-circulation-v5';SEED=ROOT/'pressure-reservoir-holdout-v3/holdout-12-123/initial.f32'
def main(out):
    start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False)
    paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-circulation-checkpoint-plan.md','scripts/benchmark_pressure_channel_circulation_checkpoint.py','scripts/audit_pressure_channel_circulation_checkpoint.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    old=json.loads((BASE/'results.json').read_text());oldrow=next(r for r in old['rows'] if r['name']=='dt-1');oldfile=BASE/'dt-1'/'report.json';oldreport=json.loads(oldfile.read_text())
    if not old['passed'] or not oldrow['passed'] or common.sha(oldfile)!=oldrow['report_sha256'] or common.sha(SEED)!=old['seed_sha256']:raise RuntimeError('prior study mismatch')
    build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel','--example','pressure_channel_circulation_checkpoint','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
    if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
    exe=out/'fixture';shutil.copy2('target/release/examples/pressure_channel_circulation_checkpoint',exe);rows=[];reports={};issues=[]
    for name in ('whole','first','resume'):
        if name=='resume' and 'first' not in reports:issues.append('no first checkpoint');break
        dest=out/name;row=common.execute([str(exe),name,str(SEED),str(out/'first'/'state.bin'),str(dest)],out/(name+'.stdout'),out/(name+'.stderr'),deadline);row['name']=name
        row['passed']=row['exit_code']==0 and row['resource_passed'] and all((dest/f).is_file() for f in ('state.bin','channel.f32','report.json'))
        if row['passed']:
            row['files']={p.name:common.sha(p) for p in dest.iterdir() if p.is_file()};reports[name]=json.loads((dest/'report.json').read_text())
        else:issues.append('run '+name)
        rows.append(row);print(json.dumps({'name':name,'passed':row['passed'],'wall_s':row['wall_s']}),flush=True)
    checks={'complete':len(reports)==3,'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
    if len(reports)==3:
        w=reports['whole'];a=reports['first'];b=reports['resume'];checks.update({'history':w['records']==a['records']+b['records']==oldreport['records'],
          'checkpoint':common.sha(out/'whole'/'state.bin')==common.sha(out/'resume'/'state.bin'),
          'field':common.sha(out/'whole'/'channel.f32')==common.sha(out/'resume'/'channel.f32')==oldrow['final_sha256'],
          'cells':w['final_cells']==b['final_cells']==oldreport['final_cells'],
          'state':all(w[k]==b[k] for k in ('time_s','network_time_s','volumes_m3','vessel_volume_m3','collision_source_reference_mass_kg','collision_source_accumulated_kg')),
          'ledger_matches_prior':w['collision_source_accumulated_kg']==oldreport['collision_source_accumulated_kg'] and w['collision_source_reference_mass_kg']==oldreport['collision_source_reference_mass_kg'],
          'split_time':a['time_s']==61*(0.12/123) and b['time_s']==123*(0.12/123)})
    result={'schema':'pressure-channel-circulation-checkpoint-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'rows':rows,'source_sha256':hashes,'binary_sha256':common.sha(exe),
      'seed_sha256':common.sha(SEED),'baseline_campaign_sha256':common.sha(BASE/'results.json'),'baseline_report_sha256':common.sha(oldfile),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
