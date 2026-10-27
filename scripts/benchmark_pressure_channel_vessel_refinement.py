#!/usr/bin/env python3
"""Fixed-channel 1D spatial refinement against the frozen linear reference."""
import argparse,json,math,shutil,time
from pathlib import Path
import validate_synthetic_shunt as common
from benchmark_pressure_channel_circulation_refinement import metrics
ROOT=Path('data/direct-flow-validation');HOLD=ROOT/'pressure-reservoir-holdout-v3';PRIOR=ROOT/'pressure-channel-circulation-refinement-v1';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');CELLS=(16,32,64,128)
def max_port_difference(a,b):return max(abs(x['vessel_outward_flow_m3_s'][i]-y['vessel_outward_flow_m3_s'][i])/1e-7 for x,y in zip(a['samples'],b['samples']) for i in (0,1))
def main(out):
    start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False)
    paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-circulation-vessel-refinement-plan.md','scripts/benchmark_pressure_channel_vessel_refinement.py','scripts/audit_pressure_channel_vessel_refinement.py','scripts/benchmark_pressure_channel_circulation_refinement.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    old=json.loads((PRIOR/'results.json').read_text());oldrow=next(x for x in old['rows'] if x['name']=='n24-steps492');oldrep=json.loads((PRIOR/'n24-steps492'/'report.json').read_text());ref=json.loads(REF.read_text());audit=json.loads(RA.read_text());hold=json.loads((HOLD/'results.json').read_text());seed=HOLD/'holdout-24-492'/'initial.f32';holdrow=next(x for x in hold['rows'] if x['name']=='holdout-24-492');rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==492)
    if not (old['passed'] and oldrow['passed'] and ref['passed'] and audit['passed'] and audit['reference_sha256']==common.sha(REF) and audit['audit_sha256']==common.sha(Path('scripts/audit_pressure_channel_circulation_wavefront.py')) and old['reference_sha256']==common.sha(REF) and common.sha(PRIOR/'n24-steps492'/'report.json')==oldrow['report_sha256'] and common.sha(seed)==holdrow['initial_sha256']):raise RuntimeError('unverified baseline')
    build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel','--example','pressure_channel_circulation_vessel_refinement','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
    if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build failed')
    exe=out/'fixture';shutil.copy2('target/release/examples/pressure_channel_circulation_vessel_refinement',exe);rows=[];m={};issues=[]
    for cells in CELLS:
        name=f'cells-{cells}';folder=out/name;row=common.execute([str(exe),str(cells),str(seed),str(folder)],out/(name+'.stdout'),out/(name+'.stderr'),deadline);row['name']=name;row['cells']=cells
        if row['exit_code'] or not row['resource_passed'] or not (folder/'report.json').exists():row['passed']=False;rows.append(row);issues.append('run '+name);continue
        report=json.loads((folder/'report.json').read_text());rec=report['records'];mass0=rec[0]['channel_initial_mass_kg']+1060*(sum(report['initial_circuit_volume_m3'])+report['initial_vessel_volume_m3']);source=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);mm=metrics(rec,rc);m[cells]=mm
        checks={'steps':len(rec)==492 and report['vessel_cells']==cells and len(report['final_cells'])==cells,'finite_positive':all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) and x['channel_maximum_mach']<=.15 for x in rec),
          'pressure':all(x['pressure_roundtrip_max_pa']<=1e-5 for x in rec),'probe':all(x['probe_transfer_max_difference_kg']<=1e-13 for x in rec),
          'channel_mass':all(abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 for x in rec),'global_mass':all(abs(x['global_mass_residual_kg'])/mass0<=1e-9 for x in rec),
          'source':source/report['collision_source_reference_mass_kg']<=1e-8 and abs(source-report['collision_source_accumulated_kg'])<=1e-23,
          'reference':max(mm['pressure_error'],mm['channel_flow_error'],mm['vessel_flow_error'])<=.05,'seed':common.sha(folder/'initial.f32')==holdrow['initial_sha256'],
          'prior_replay':cells!=16 or (rec==oldrep['records'] and common.sha(folder/'final.f32')==oldrow['final_sha256'])}
        row.update({'checks':checks,'passed':all(checks.values()),'metrics':mm,'absolute_source_kg':source,'initial_sha256':common.sha(folder/'initial.f32'),'final_sha256':common.sha(folder/'final.f32'),'report_sha256':common.sha(folder/'report.json')});rows.append(row)
        if not row['passed']:issues.append('checks '+name)
        print(json.dumps({'case':name,'passed':row['passed'],'pressure':mm['pressure_error'],'channel_flow':mm['channel_flow_error'],'vessel_flow':mm['vessel_flow_error'],'wall_s':row['wall_s']}),flush=True)
    gates={'complete':len(m)==4};sensitivity={}
    if len(m)==4:
        coarse=max_port_difference(m[32],m[64]);fine=max_port_difference(m[64],m[128]);sensitivity={'32_to_64':coarse,'64_to_128':fine}
        gates.update({'reference_trend':all(m[a]['vessel_flow_error']>m[b]['vessel_flow_error'] for a,b in ((16,32),(32,64),(64,128))),'phase_sensitivity':fine<=.01 and fine<=coarse})
    checks={'complete':len(rows)==4 and all(x['passed'] for x in rows),'gates':all(gates.values()),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
    result={'schema':'pressure-channel-vessel-refinement-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'sensitivity':sensitivity,'issues':issues,'rows':rows,'source_sha256':hashes,'binary_sha256':common.sha(exe),
      'reference_sha256':common.sha(REF),'reference_audit_sha256':common.sha(RA),'prior_campaign_sha256':common.sha(PRIOR/'results.json'),'seed_sha256':common.sha(seed),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'sensitivity':sensitivity,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
