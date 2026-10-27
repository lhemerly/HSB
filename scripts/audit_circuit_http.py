#!/usr/bin/env python3
"""Reconstruct the saved in-process HTTP comparison and numerical gates."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as prior

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def lookup(report):
    found={}
    for s in report['scenarios']:
        found[s['scenario_id'],'baseline']=(s['baseline'],None)
        for c in s['candidates']:found[s['scenario_id'],c['candidate_id']]=(c['outcome'],c['difference'])
    return found
def audit(root,build):
    result=json.loads((root/'results.json').read_text());checks=json.loads(build.read_text());workflow=root/'workflow';issues=[];rows=[]
    if not result['passed'] or not checks['passed']:issues.append('campaign or build failed')
    if result['binary_sha256']!=checks['binary_sha256'] or sha(root/'research-http')!=result['binary_sha256']:issues.append('binary binding')
    for path,digest in result['source_sha256'].items():
        if sha(root/'sources'/path)!=digest or sha(Path(path))!=digest:issues.append('campaign source hash '+path)
    for path,digest in checks['source_sha256'].items():
        if sha(build.parent/'sources'/path)!=digest or sha(Path(path))!=digest:issues.append('build source hash '+path)
    for command in checks['commands']:
        name=command['name']
        if sha(build.parent/(name+'.stdout'))!=command['stdout_sha256'] or sha(build.parent/(name+'.stderr'))!=command['stderr_sha256']:
            issues.append('build log hash '+name)
        if command['exit_code']!=0 or command['wall_s']>120:issues.append('build command failed or exceeded budget '+name)
    for name,digest in result['workflow_sha256'].items():
        if sha(workflow/name)!=digest:issues.append('workflow file hash '+name)
    if sha(root/'workflow.stdout')!=result['execution']['stdout_sha256'] or sha(root/'workflow.stderr')!=result['execution']['stderr_sha256']:issues.append('workflow log hash')
    if sha(root/'build.stdout')!=result['build_stdout_sha256'] or sha(root/'build.stderr')!=result['build_stderr_sha256']:issues.append('campaign build log hash')
    metadata=json.loads((workflow/'metadata.json').read_text());responses={x:json.loads((workflow/f'response-{x}.json').read_text()) for x in (200000,250000)}
    requests={x:json.loads((workflow/f'request-{x}.json').read_text()) for x in (200000,250000)}
    left=requests[200000];right=requests[250000]
    if left['plan']['integrator'].pop('maximum_attempts')!=200000 or right['plan']['integrator'].pop('maximum_attempts')!=250000 or left!=right:issues.append('inputs changed beyond attempt budget')
    for budget,response in responses.items():
        if sha(workflow/f'normalized-{budget}.json')!=response['normalized_manifest_sha256']:issues.append('normalized hash '+str(budget))
        if response['report']['clinical_validation'] is not False:issues.append('clinical claim')
    control=lookup(responses[200000]['report']);actual=lookup(responses[250000]['report'])
    if control['nominal','baseline'][0]['status']!='failed' or any(control['nominal',c][1] is not None for c in ('partial','closed')):issues.append('control failure not preserved')
    if metadata['retained_cases']!=0 or metadata['sessions']!=0 or any(x['status']!=200 for x in metadata['runs']):issues.append('state or HTTP status')
    manifest=responses[250000]['manifest'];plan=manifest['plan'];scenarios={s['id']:s for s in manifest['scenarios']};candidates={c['id']:c for c in manifest['candidates']}
    for (sid,name),(outcome,diff) in actual.items():
        if outcome['status']!='passed_numerical_checks':issues.append('unexpected status '+sid+' '+name);continue
        d=outcome['data'];v=np.array(d['trajectory']['volumes_m3']);q=np.array(d['trajectory']['cumulative_transfer_m3']);t=np.array(d['trajectory']['times_seconds']);count=plan['samples_per_cycle']
        source=scenarios[sid];edges=[(e['from'],e['to']) for e in source['connections']]
        if name!='baseline' and candidates[name]['restriction']['kind']=='closed':edges.pop(candidates[name]['connection_index'])
        initial=np.array([c['initial_volume_m3'] for c in source['compartments']]);lim=plan['limits'];
        if not np.array_equal(v[0],initial):issues.append('initial mismatch '+sid+' '+name)
        drift=float(np.max(np.abs(v.sum(axis=1)/v[0].sum()-1.)));a=v[1:count+2];b=v[1+count:2*count+2]
        periodic=float(np.max(np.abs(a-b)/np.maximum(np.maximum(np.abs(a),np.abs(b)),lim['periodic_volume_floor_m3'])))
        dq=np.diff(q,axis=0);dv=np.diff(v,axis=0);net=np.zeros_like(dv)
        for i,(aa,bb) in enumerate(edges):net[:,aa]-=dq[:,i];net[:,bb]+=dq[:,i]
        tol=lim['node_balance_absolute_m3']+lim['node_balance_relative']*np.abs(dq).sum(axis=1);balance=float(np.max(np.abs(dv-net)/tol[:,None]))
        passed=bool(np.all(v>0) and drift<=lim['maximum_relative_volume_drift'] and periodic<=lim['maximum_periodic_volume_difference'] and balance<=1.)
        if not passed or not d['checks']['passed']:issues.append('numeric gate '+sid+' '+name)
        duration=t[-1]-t[-count-1];mean=(q[-1]-q[-count-1])/duration
        if name!='baseline' and candidates[name]['restriction']['kind']=='closed':mean=np.insert(mean,candidates[name]['connection_index'],0.)
        if np.max(np.abs(mean-np.array(d['summary']['mean_connection_flow_m3_s'])))>1e-12:issues.append('flow summary '+sid+' '+name)
        p=np.array([prior.pressure(time,(values*1e6).tolist()) for time,values in zip(t[-count-1:],v[-count-1:])])*133.322387415
        spans=np.column_stack((p.min(axis=0),p.max(axis=0)))
        if np.max(np.abs(spans-np.array(d['summary']['sampled_pressure_range_pa'])))>1e-8:issues.append('pressure summary '+sid+' '+name)
        if (name=='baseline')!=(diff is None):issues.append('difference availability '+sid+' '+name)
        rows.append({'scenario':sid,'candidate':name,'relative_volume_drift':drift,'periodic_difference':periodic,'node_balance_tolerance_fraction':balance,'passed':passed})
    return {'schema':'circuit-http-audit-v1','passed':not issues and len(rows)==9,'issues':issues,'results_sha256':sha(root/'results.json'),
        'build_checks_sha256':sha(build),'audit_script_sha256':sha(Path(__file__)),'rows':rows}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--build',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=audit(a.input,a.build);a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues'],'cases':len(result['rows'])}));raise SystemExit(0 if result['passed'] else 2)
