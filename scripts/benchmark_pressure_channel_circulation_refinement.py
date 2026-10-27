#!/usr/bin/env python3
"""Multiscale channel refinement against frozen continuous linear reference."""
import argparse,json,math,shutil,time
from pathlib import Path
import validate_synthetic_shunt as common
ROOT=Path('data/direct-flow-validation');HOLD=ROOT/'pressure-reservoir-holdout-v3';PRIOR=ROOT/'pressure-channel-circulation-v5';REFERENCE=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';AUDIT=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');CASES=((12,123),(24,492),(24,984),(24,1968))
def metrics(rec,ref):
    ps=ref['pressure_scale_pa'];qs=ref['flow_scale_m3_s'];samples=[];pe=[];qe=[];ve=[]
    for p in ref['samples']:
        x=rec[p['step']-1];l,r=x['pressure_pa'];qin=-x['inlet_outward_nominal_m3_s'];qout=x['outlet_outward_nominal_m3_s'];ports=[z['outward_flow_m3_s'] for z in x['ports']]
        pe.append(max(abs(l-p['pressure_pa'][0]),abs(r-p['pressure_pa'][1]),abs((l-r)-p['pressure_difference_pa']))/ps)
        qe.append(max(abs(qin-p['channel_flow_m3_s']),abs(qout-p['channel_flow_m3_s']))/qs)
        ve.append(max(abs(ports[i]-p['vessel_outward_flow_m3_s'][i]) for i in (0,1))/qs)
        samples.append({'step':p['step'],'pressure_pa':[l,r],'pressure_difference_pa':l-r,'channel_flow_m3_s':[qin,qout],'vessel_outward_flow_m3_s':ports,'reference':p})
    return {'pressure_error':max(pe),'channel_flow_error':max(qe),'vessel_flow_error':max(ve),'samples':samples}
def main(out):
    start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False)
    paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-circulation-reference-plan.md','docs/pressure-channel-circulation-wavefront-reference-plan.md','scripts/benchmark_pressure_channel_circulation_refinement.py','scripts/audit_pressure_channel_circulation_refinement.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    ref=json.loads(REFERENCE.read_text());audit=json.loads(AUDIT.read_text());hold=json.loads((HOLD/'results.json').read_text());previous=json.loads((PRIOR/'results.json').read_text());oldrow=next(x for x in previous['rows'] if x['name']=='dt-3');oldrep=json.loads((PRIOR/'dt-3'/'report.json').read_text())
    if not (ref['passed'] and audit['passed'] and audit['reference_sha256']==common.sha(REFERENCE) and audit['audit_sha256']==common.sha(Path('scripts/audit_pressure_channel_circulation_wavefront.py')) and hold['passed'] and previous['passed'] and common.sha(PRIOR/'dt-3'/'report.json')==oldrow['report_sha256']):raise RuntimeError('unverified reference or baseline')
    build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel','--example','pressure_channel_circulation_refinement','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
    if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build failed')
    exe=out/'fixture';shutil.copy2('target/release/examples/pressure_channel_circulation_refinement',exe);rows=[];measure={};issues=[];inputs={}
    for n,steps in CASES:
        key=f'holdout-{n}-{steps}';name=f'n{n}-steps{steps}';base=next(x for x in hold['rows'] if x['name']==key);seed=HOLD/key/'initial.f32';refcase=next(x for x in ref['cases'] if x['n']==n and x['steps']==steps)
        if not base['passed'] or common.sha(seed)!=base['initial_sha256']:raise RuntimeError('seed '+name)
        inputs[name]={'seed_sha256':common.sha(seed),'prior_channel_report_sha256':base['report_sha256']}
        folder=out/name;row=common.execute([str(exe),str(n),str(steps),'0.000125',str(seed),str(folder)],out/(name+'.stdout'),out/(name+'.stderr'),deadline);row['name']=name;row['n']=n;row['steps']=steps
        if row['exit_code'] or not row['resource_passed'] or not (folder/'report.json').exists():row['passed']=False;rows.append(row);issues.append('run '+name);continue
        report=json.loads((folder/'report.json').read_text());rec=report['records'];mass0=rec[0]['channel_initial_mass_kg']+1060*(sum(report['initial_circuit_volume_m3'])+report['initial_vessel_volume_m3']);source=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);m=metrics(rec,refcase)
        checks={'steps':len(rec)==steps,'finite_positive':all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) and x['channel_maximum_mach']<=.15 for x in rec),
          'pressure':all(x['pressure_roundtrip_max_pa']<=1e-5 for x in rec),'probe':all(x['probe_transfer_max_difference_kg']<=1e-13 for x in rec),
          'channel_mass':all(abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 for x in rec),'global_mass':all(abs(x['global_mass_residual_kg'])/mass0<=1e-9 for x in rec),
          'source':source/report['collision_source_reference_mass_kg']<=1e-8 and abs(source-report['collision_source_accumulated_kg'])<=1e-23,
          'reference':max(m['pressure_error'],m['channel_flow_error'],m['vessel_flow_error'])<=.05,'seed':common.sha(folder/'initial.f32')==base['initial_sha256'],
          'prior_replay':n!=12 or (rec==oldrep['records'] and common.sha(folder/'final.f32')==oldrow['final_sha256'])}
        row.update({'checks':checks,'passed':all(checks.values()),'metrics':m,'source_absolute_kg':source,'initial_sha256':common.sha(folder/'initial.f32'),'final_sha256':common.sha(folder/'final.f32'),'report_sha256':common.sha(folder/'report.json')});rows.append(row);measure[(n,steps)]=m
        if not row['passed']:issues.append('checks '+name)
        print(json.dumps({'case':name,'passed':row['passed'],'pressure':m['pressure_error'],'channel_flow':m['channel_flow_error'],'vessel_flow':m['vessel_flow_error'],'wall_s':row['wall_s']}),flush=True)
    gates={'complete':len(measure)==4};difference={}
    if len(measure)==4:
        a=measure[(12,123)];b=measure[(24,492)];ps=next(x for x in ref['cases'] if x['n']==24 and x['steps']==492)['pressure_scale_pa'];qs=1e-7;last=lambda s:measure[(24,s)]['samples'][-1]
        dp=[abs(last(x)['pressure_difference_pa']-last(y)['pressure_difference_pa'])/ps for x,y in ((492,984),(984,1968))];dq=[abs(last(x)['channel_flow_m3_s'][1]-last(y)['channel_flow_m3_s'][1])/qs for x,y in ((492,984),(984,1968))]
        difference={'pressure':dp,'outlet_flow':dq};gates.update({'pressure_refinement':b['pressure_error']<a['pressure_error'],'channel_flow_refinement':b['channel_flow_error']<a['channel_flow_error'],
          'pressure_sensitivity':dp[1]<=.02 and dp[1]<=dp[0],'flow_sensitivity':dq[1]<=.02 and dq[1]<=dq[0]})
    checks={'complete':len(rows)==4 and all(x['passed'] for x in rows),'gates':all(gates.values()),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
    result={'schema':'pressure-channel-circulation-refinement-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'time_differences':difference,'issues':issues,'rows':rows,'inputs':inputs,'source_sha256':hashes,
      'binary_sha256':common.sha(exe),'reference_sha256':common.sha(REFERENCE),'reference_audit_sha256':common.sha(AUDIT),'prior_campaign_sha256':common.sha(PRIOR/'results.json'),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'differences':difference,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
