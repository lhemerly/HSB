#!/usr/bin/env python3
"""Recorded-substep replay and audit of the finer 1D study."""
import argparse,json,math,shutil,struct,time
from pathlib import Path
import validate_synthetic_shunt as common
from benchmark_pressure_channel_circulation_refinement import metrics
from benchmark_pressure_channel_vessel_refinement import max_port_difference
ROOT=Path('data/direct-flow-validation');HOLD=ROOT/'pressure-reservoir-holdout-v3';PRIOR=ROOT/'pressure-channel-vessel-fine-v1';FAILED=ROOT/'pressure-channel-vessel-refinement-v1';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');CASES=(('control',128,.000125),('fine128',128,.000025),('fine256',256,.000025),('fine512',512,.000025))
def main(out):
    start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False)
    paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-circulation-substep-trace-plan.md','scripts/benchmark_pressure_channel_vessel_trace.py','scripts/audit_pressure_channel_vessel_trace.py','scripts/benchmark_pressure_channel_vessel_refinement.py','scripts/benchmark_pressure_channel_circulation_refinement.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    old=json.loads((PRIOR/'results.json').read_text());failed=json.loads((FAILED/'results.json').read_text());oldrows={x['name']:x for x in old['rows']};ref=json.loads(REF.read_text());audit=json.loads(RA.read_text());hold=json.loads((HOLD/'results.json').read_text());seed=HOLD/'holdout-24-492'/'initial.f32';holdrow=next(x for x in hold['rows'] if x['name']=='holdout-24-492');rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==492)
    if not (old['passed'] and not failed['passed'] and not failed['gates']['phase_sensitivity'] and ref['passed'] and audit['passed'] and audit['reference_sha256']==common.sha(REF) and audit['audit_sha256']==common.sha(Path('scripts/audit_pressure_channel_circulation_wavefront.py')) and old['reference_sha256']==common.sha(REF) and common.sha(seed)==holdrow['initial_sha256']):raise RuntimeError('unverified baseline')
    build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel','--example','pressure_channel_circulation_vessel_trace','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
    if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build failed')
    exe=out/'fixture';shutil.copy2('target/release/examples/pressure_channel_circulation_vessel_trace',exe);rows=[];m={};traces={};issues=[]
    for name,cells,dt in CASES:
        prior=oldrows[name];oldrep=json.loads((PRIOR/name/'report.json').read_text())
        if not prior['passed'] or common.sha(PRIOR/name/'report.json')!=prior['report_sha256']:raise RuntimeError('prior '+name)
        folder=out/name;row=common.execute([str(exe),str(cells),str(dt),str(seed),str(folder)],out/(name+'.stdout'),out/(name+'.stderr'),deadline);row.update({'name':name,'cells':cells,'maximum_step_s':dt})
        if row['exit_code'] or not row['resource_passed'] or not (folder/'report.json').exists():row['passed']=False;rows.append(row);issues.append('run '+name);continue
        report=json.loads((folder/'report.json').read_text());rec=report['records'];without_trace=[{k:v for k,v in x.items() if k!='network_substeps_s'} for x in rec];mass0=rec[0]['channel_initial_mass_kg']+1060*(sum(report['initial_circuit_volume_m3'])+report['initial_vessel_volume_m3']);source=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);mm=metrics(rec,rc);m[name]=mm;traces[name]=[[struct.pack('<d',v).hex() for v in (x['network_substeps_s'] or [])] for x in rec]
        checks={'steps':len(rec)==492 and report['vessel_cells']==cells and len(report['final_cells'])==cells,'finite_positive':all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) and x['channel_maximum_mach']<=.15 for x in rec),
          'pressure':all(x['pressure_roundtrip_max_pa']<=1e-5 for x in rec),'probe':all(x['probe_transfer_max_difference_kg']<=1e-13 for x in rec),
          'channel_mass':all(abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 for x in rec),'global_mass':all(abs(x['global_mass_residual_kg'])/mass0<=1e-9 for x in rec),
          'source':source/report['collision_source_reference_mass_kg']<=1e-8 and abs(source-report['collision_source_accumulated_kg'])<=1e-23,
          'reference':max(mm['pressure_error'],mm['channel_flow_error'],mm['vessel_flow_error'])<=.05,'seed':common.sha(folder/'initial.f32')==holdrow['initial_sha256'],
          'prior_replay':without_trace==oldrep['records'] and common.sha(folder/'final.f32')==prior['final_sha256'],
          'fixed_substeps':name=='control' or all(x['network_steps']==10 and x['network_attempts']==10 for x in rec),
          'trace_contract':name=='control' or all(isinstance(x['network_substeps_s'],list) and len(x['network_substeps_s'])==10 and all(math.isfinite(v) and 0<v<=.000025 for v in x['network_substeps_s']) and abs(math.fsum(x['network_substeps_s'])-(x['time_s']-(rec[i-1]['time_s'] if i else 0.)))<=1e-15 for i,x in enumerate(rec))}
        row.update({'checks':checks,'passed':all(checks.values()),'metrics':mm,'absolute_source_kg':source,'initial_sha256':common.sha(folder/'initial.f32'),'final_sha256':common.sha(folder/'final.f32'),'report_sha256':common.sha(folder/'report.json')});rows.append(row)
        if not row['passed']:issues.append('checks '+name)
        print(json.dumps({'case':name,'passed':row['passed'],'vessel_flow':mm['vessel_flow_error'],'wall_s':row['wall_s']}),flush=True)
    gates={'complete':len(m)==4};sensitivity={}
    if len(m)==4:
        coarse=max_port_difference(m['fine128'],m['fine256']);fine=max_port_difference(m['fine256'],m['fine512']);temporal=max_port_difference(m['control'],m['fine128']);sensitivity={'128_to_256':coarse,'256_to_512':fine,'128_time_control':temporal}
        gates.update({'reference_trend':m['fine128']['vessel_flow_error']>m['fine256']['vessel_flow_error']>m['fine512']['vessel_flow_error'],'phase_sensitivity':fine<=.01 and fine<=coarse,'time_control':temporal<=.01,'identical_schedule':traces['fine128']==traces['fine256']==traces['fine512']})
    checks={'complete':len(rows)==4 and all(x['passed'] for x in rows),'gates':all(gates.values()),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
    result={'schema':'pressure-channel-vessel-trace-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'sensitivity':sensitivity,'issues':issues,'rows':rows,'source_sha256':hashes,'binary_sha256':common.sha(exe),
      'reference_sha256':common.sha(REF),'reference_audit_sha256':common.sha(RA),'prior_campaign_sha256':common.sha(PRIOR/'results.json'),'failed_campaign_sha256':common.sha(FAILED/'results.json'),'seed_sha256':common.sha(seed),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'sensitivity':sensitivity,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
