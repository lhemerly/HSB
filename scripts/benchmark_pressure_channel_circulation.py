#!/usr/bin/env python3
"""Predeclared synthetic 3D/0D/1D timestep-sensitivity campaign."""
import argparse,json,math,shutil,time
from pathlib import Path
import validate_synthetic_shunt as common
ROOT=Path('data/direct-flow-validation');BASE=ROOT/'pressure-reservoir-holdout-v3';KEY='holdout-12-123';STEPS=(.001,.0005,.00025,.000125);PHASES=(31,62,92,123)
def phase(x):
    return [*x['pressure_pa'],-x['inlet_outward_nominal_m3_s'],x['outlet_outward_nominal_m3_s'],*[p['outward_flow_m3_s'] for p in x['ports']]]
def difference(a,b):
    return max(abs(x-y)/(0.462 if i<2 else 1e-7) for aa,bb in zip(a,b) for i,(x,y) in enumerate(zip(aa,bb)))
def main(out):
    start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False)
    paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-circulation-plan.md','scripts/benchmark_pressure_channel_circulation.py','scripts/audit_pressure_channel_circulation.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    old=json.loads((BASE/'results.json').read_text());oldrow=next(x for x in old['rows'] if x['name']==KEY);prev=BASE/KEY;oldreport=json.loads((prev/'report.json').read_text());seed=prev/'initial.f32'
    if not old['passed'] or not oldrow['passed'] or common.sha(seed)!=oldrow['initial_sha256'] or common.sha(prev/'report.json')!=oldrow['report_sha256']:raise RuntimeError('frozen baseline')
    build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel','--example','pressure_channel_circulation','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
    if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build failed')
    exe=out/'fixture';shutil.copy2('target/release/examples/pressure_channel_circulation',exe);rows=[];series={};issues=[]
    for i,dt in enumerate(STEPS):
        name='dt-'+str(i);folder=out/name;row=common.execute([str(exe),str(dt),str(seed),str(folder)],out/(name+'.stdout'),out/(name+'.stderr'),deadline);row['name']=name;row['maximum_step_s']=dt
        if row['exit_code'] or not row['resource_passed'] or not (folder/'report.json').exists():row['passed']=False;rows.append(row);issues.append('run '+name);continue
        report=json.loads((folder/'report.json').read_text());rec=report['records'];initial_mass=rec[0]['channel_initial_mass_kg'];mass0=initial_mass+1060*(sum(report['initial_circuit_volume_m3'])+report['initial_vessel_volume_m3']);source=math.fsum(abs(z['collision_mass_change_kg']) for z in rec)
        checks={'steps':len(rec)==123,'finite_positive':all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) and x['channel_maximum_mach']<=.15 for x in rec),
          'pressure':all(x['pressure_roundtrip_max_pa']<=1e-5 for x in rec),'probe':all(x['probe_transfer_max_difference_kg']<=1e-13 for x in rec),
          'channel_mass':all(abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 for x in rec),
          'global_mass':all(abs(x['global_mass_residual_kg'])/mass0<=1e-9 for x in rec),
          'source':source/initial_mass<=1e-8 and abs(source-report['collision_source_accumulated_kg'])<=1e-23 and report['collision_source_reference_mass_kg']==initial_mass,
          'port_contract':all(len(x['ports'])==2 and all(not p['blocked'] and math.isfinite(p['outward_flow_m3_s']) for p in x['ports']) for x in rec),
          'seed':common.sha(folder/'initial.f32')==oldrow['initial_sha256']}
        samples=[phase(rec[j-1]) for j in PHASES];series[dt]=samples;last=rec[-1];baseline=oldreport['records'][-1]
        feedback={'max_pressure_difference_pa':max(abs(last['pressure_pa'][j]-baseline['pressure_pa'][j]) for j in (0,1)),
          'max_channel_flow_difference_m3_s':max(abs(last[k]-baseline[k]) for k in ('inlet_outward_nominal_m3_s','outlet_outward_nominal_m3_s'))}
        checks['feedback']=feedback['max_pressure_difference_pa']>=1e-8 and feedback['max_channel_flow_difference_m3_s']>=1e-12
        row.update({'checks':checks,'passed':all(checks.values()),'samples':samples,'feedback':feedback,'absolute_source_kg':source,
          'initial_sha256':common.sha(folder/'initial.f32'),'final_sha256':common.sha(folder/'final.f32'),'report_sha256':common.sha(folder/'report.json')})
        rows.append(row)
        if not row['passed']:issues.append('checks '+name)
        print(json.dumps({'case':name,'passed':row['passed'],'feedback':feedback,'wall_s':row['wall_s']}),flush=True)
    comparisons={};gates={'complete':len(series)==4}
    if len(series)==4:
        coarse=difference(series[.0005],series[.00025]);fine=difference(series[.00025],series[.000125]);comparisons={'coarse':coarse,'fine':fine,'metric':'maximum normalized phase difference over pressures and channel/1D port flows'}
        gates.update({'time_absolute':fine<=.02,'time_nonincreasing':fine<=coarse})
    checks={'complete':len(rows)==4 and all(r['passed'] for r in rows),'gates':all(gates.values()),'sources':all(common.sha(p)==h for p,h in hashes.items()),
      'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
    result={'schema':'pressure-channel-circulation-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'comparisons':comparisons,'rows':rows,'issues':issues,
      'source_sha256':hashes,'binary_sha256':common.sha(exe),'seed_sha256':common.sha(seed),'baseline_campaign_sha256':common.sha(BASE/'results.json'),'baseline_report_sha256':common.sha(prev/'report.json'),
      'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'comparisons':comparisons}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
