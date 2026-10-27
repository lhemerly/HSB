#!/usr/bin/env python3
"""Independently audit bundle hashes, replay, and saved 0D comparison gates."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as prior

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def audit(root,build):
    result=json.loads((root/'results.json').read_text());checks_build=json.loads(build.read_text());issues=[];rows=[]
    if not result['passed'] or not checks_build['passed']:issues.append('campaign or build failed')
    if result['binary_sha256']!=checks_build['binary_sha256'] or sha(root/'hemo-research')!=result['binary_sha256']:issues.append('binary binding')
    for path,digest in result['source_sha256'].items():
        if sha(root/'sources'/path)!=digest or sha(Path(path))!=digest:issues.append('source hash '+path)
    for path,digest in checks_build['source_sha256'].items():
        if sha(build.parent/'sources'/path)!=digest or sha(Path(path))!=digest:issues.append('build source hash '+path)
    for run in result['runs']:
        name=run['name']
        if sha(root/(name+'.stdout'))!=run['stdout_sha256'] or sha(root/(name+'.stderr'))!=run['stderr_sha256']:issues.append('command log hash '+name)
        if (run['exit_code']==0)!=run['expected_success'] or not run['resource_passed']:issues.append('command outcome '+name)
    bundles=[root/'bundle',root/'replay'];records=[];reports=[]
    for bundle in bundles:
        c=json.loads((bundle/'checksums.json').read_text());rec=json.loads((bundle/'run.json').read_text());manifest=json.loads((bundle/'manifest.json').read_text());report=json.loads((bundle/'report.json').read_text())
        for name,key in [('manifest.json','manifest_sha256'),('report.json','report_sha256'),('run.json','run_sha256')]:
            if sha(bundle/name)!=c[key]:issues.append('bundle hash '+str(bundle/name))
        if manifest['case_kind']!='synthetic' or report['clinical_validation'] is not False or report['case_id']!=manifest['case_id']:issues.append('case metadata mismatch')
        if rec['executable_sha256']!=sha(root/'hemo-research') or rec['manifest_sha256']!=c['manifest_sha256'] or rec['report_sha256']!=c['report_sha256']:issues.append('run metadata mismatch')
        records.append(rec);reports.append(report)
    if sha(bundles[0]/'report.json')!=sha(bundles[1]/'report.json') or records[1]['report_bitwise_matches'] is not True or records[1]['replay_of_report_sha256']!=records[0]['report_sha256']:
        issues.append('replay mismatch')
    manifest=json.loads((bundles[0]/'manifest.json').read_text());plan=manifest['plan'];scenarios={s['id']:s for s in manifest['scenarios']};candidates={c['id']:c for c in manifest['candidates']}
    for scenario in reports[0]['scenarios']:
        sid=scenario['scenario_id'];source=scenarios[sid];runs=[('baseline',scenario['baseline'],None)]+[(c['candidate_id'],c['outcome'],c['difference']) for c in scenario['candidates']]
        for name,outcome,diff in runs:
            if outcome['status']!='passed_numerical_checks':issues.append('unexpected run outcome '+sid+' '+name);continue
            d=outcome['data'];v=np.array(d['trajectory']['volumes_m3']);q=np.array(d['trajectory']['cumulative_transfer_m3']);t=np.array(d['trajectory']['times_seconds'])
            edges=[(e['from'],e['to']) for e in source['connections']]
            if name!='baseline' and candidates[name]['restriction']['kind']=='closed':edges.pop(candidates[name]['connection_index'])
            count=plan['samples_per_cycle'];initial=np.array([c['initial_volume_m3'] for c in source['compartments']]);limits=plan['limits']
            if not np.array_equal(v[0],initial):issues.append('initial state mismatch '+sid+' '+name)
            drift=float(np.max(np.abs(v.sum(axis=1)/v[0].sum()-1.)));a=v[1:count+2];b=v[1+count:2*count+2]
            periodic=float(np.max(np.abs(a-b)/np.maximum(np.maximum(np.abs(a),np.abs(b)),limits['periodic_volume_floor_m3'])))
            dq=np.diff(q,axis=0);dv=np.diff(v,axis=0);net=np.zeros_like(dv)
            for i,(a_idx,b_idx) in enumerate(edges):net[:,a_idx]-=dq[:,i];net[:,b_idx]+=dq[:,i]
            tol=limits['node_balance_absolute_m3']+limits['node_balance_relative']*np.abs(dq).sum(axis=1)
            balance=float(np.max(np.abs(dv-net)/tol[:,None]));passes=bool(np.all(v>0) and drift<=limits['maximum_relative_volume_drift'] and periodic<=limits['maximum_periodic_volume_difference'] and balance<=1.)
            if not passes or not d['checks']['passed']:issues.append('numerical gates '+sid+' '+name)
            if abs(drift-d['checks']['relative_volume_drift'])>1e-12 or abs(periodic-d['checks']['periodic_volume_difference'])>1e-12 or abs(balance-d['checks']['node_balance_tolerance_fraction'])>1e-8:issues.append('diagnostics '+sid+' '+name)
            duration=t[-1]-t[-count-1];mean=(q[-1]-q[-count-1])/duration
            if name!='baseline' and candidates[name]['restriction']['kind']=='closed':mean=np.insert(mean,candidates[name]['connection_index'],0.)
            if np.max(np.abs(mean-np.array(d['summary']['mean_connection_flow_m3_s'])))>1e-12:issues.append('flow summary '+sid+' '+name)
            pressures=np.array([prior.pressure(time,(values*1e6).tolist()) for time,values in zip(t[-count-1:],v[-count-1:])])*133.322387415
            spans=np.column_stack((pressures.min(axis=0),pressures.max(axis=0)))
            if np.max(np.abs(spans-np.array(d['summary']['sampled_pressure_range_pa'])))>1e-8:issues.append('pressure summary '+sid+' '+name)
            if (name=='baseline')!=(diff is None):issues.append('difference availability '+sid+' '+name)
            rows.append({'scenario':sid,'candidate':name,'drift':drift,'periodic_difference':periodic,'balance_tolerance_fraction':balance,'passed':passes})
    return {'schema':'circuit-manifest-audit-v1','passed':not issues and len(rows)==9,'issues':issues,'results_sha256':sha(root/'results.json'),
        'build_checks_sha256':sha(build),'script_sha256':sha(Path(__file__)),'rows':rows}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--build',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    report=audit(a.input,a.build);a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({'passed':report['passed'],'issues':report['issues'],'cases':len(report['rows'])}));raise SystemExit(0 if report['passed'] else 2)
