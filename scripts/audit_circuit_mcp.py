#!/usr/bin/env python3
"""Audit archived MCP stdio envelopes and independently reconstruct numeric gates."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as prior

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def lookup(report):
    result={}
    for s in report['scenarios']:
        result[s['scenario_id'],'baseline']=(s['baseline'],None)
        for c in s['candidates']:result[s['scenario_id'],c['candidate_id']]=(c['outcome'],c['difference'])
    return result
def audit(root,build):
    r=json.loads((root/'results.json').read_text());b=json.loads(build.read_text());folder=root/'workflow';issues=[];rows=[]
    if not r['passed'] or not b['passed']:issues.append('campaign or build failed')
    if r['binary_sha256']!=b['binary_sha256'] or sha(root/'research-stdio')!=r['binary_sha256']:issues.append('binary binding')
    for path,digest in r['source_sha256'].items():
        if sha(root/'sources'/path)!=digest or sha(Path(path))!=digest:issues.append('source hash '+path)
    for path,digest in b['source_sha256'].items():
        if sha(build.parent/'sources'/path)!=digest or sha(Path(path))!=digest:issues.append('build source hash '+path)
    for command in b['commands']:
        name=command['name']
        if sha(build.parent/(name+'.stdout'))!=command['stdout_sha256'] or sha(build.parent/(name+'.stderr'))!=command['stderr_sha256']:issues.append('build log hash '+name)
        if command['exit_code']!=0 or command['wall_s']>120:issues.append('build command failed or exceeded budget '+name)
    for name,digest in r['workflow_sha256'].items():
        if sha(folder/name)!=digest:issues.append('workflow hash '+name)
    if sha(root/'workflow.stdout')!=r['execution']['stdout_sha256'] or sha(root/'workflow.stderr')!=r['execution']['stderr_sha256']:issues.append('workflow log hash')
    if sha(root/'build.stdout')!=r['build_stdout_sha256'] or sha(root/'build.stderr')!=r['build_stderr_sha256']:issues.append('campaign build log hash')
    priorroot=Path('data/circuit-http-v2');priorpath=priorroot/'results.json'
    if sha(priorpath)!=r['prior_http_results_sha256']:issues.append('prior HTTP results hash')
    metadata=json.loads((folder/'metadata.json').read_text())
    if metadata['retained_cases']!=0 or metadata['sessions']!=0:issues.append('state retained')
    responses={}
    for attempts in (200000,250000):
        response=json.loads((folder/f'response-{attempts}.json').read_text());result=response['result'];structured=result['structuredContent']
        if result['isError'] is not False or structured['policy']['version']!='individual-cases-v1' or json.loads(result['content'][0]['text'])!=structured:issues.append('MCP envelope '+str(attempts))
        data=structured['data'];prior_http=json.loads((priorroot/'workflow'/f'response-{attempts}.json').read_text())
        if data!=prior_http:issues.append('MCP HTTP mismatch '+str(attempts))
        if data['normalized_manifest_sha256']!=sha(priorroot/'workflow'/f'normalized-{attempts}.json'):issues.append('manifest hash '+str(attempts))
        responses[attempts]=data
    control=lookup(responses[200000]['report']);actual=lookup(responses[250000]['report'])
    if control['nominal','baseline'][0]['status']!='failed' or any(control['nominal',c][1] is not None for c in ('partial','closed')):issues.append('200000 failure missing')
    manifest=responses[250000]['manifest'];plan=manifest['plan'];scenarios={s['id']:s for s in manifest['scenarios']};candidates={c['id']:c for c in manifest['candidates']}
    for (sid,name),(outcome,diff) in actual.items():
        if outcome['status']!='passed_numerical_checks':issues.append('outcome '+sid+' '+name);continue
        data=outcome['data'];v=np.array(data['trajectory']['volumes_m3']);q=np.array(data['trajectory']['cumulative_transfer_m3']);t=np.array(data['trajectory']['times_seconds']);count=plan['samples_per_cycle']
        source=scenarios[sid];edges=[(e['from'],e['to']) for e in source['connections']]
        if name!='baseline' and candidates[name]['restriction']['kind']=='closed':edges.pop(candidates[name]['connection_index'])
        initial=np.array([c['initial_volume_m3'] for c in source['compartments']]);lim=plan['limits']
        if not np.array_equal(v[0],initial):issues.append('initial state '+sid+' '+name)
        drift=float(np.max(np.abs(v.sum(axis=1)/v[0].sum()-1.)));a=v[1:count+2];bstate=v[1+count:2*count+2]
        periodic=float(np.max(np.abs(a-bstate)/np.maximum(np.maximum(np.abs(a),np.abs(bstate)),lim['periodic_volume_floor_m3'])))
        dq=np.diff(q,axis=0);dv=np.diff(v,axis=0);net=np.zeros_like(dv)
        for i,(aa,bb) in enumerate(edges):net[:,aa]-=dq[:,i];net[:,bb]+=dq[:,i]
        tol=lim['node_balance_absolute_m3']+lim['node_balance_relative']*np.abs(dq).sum(axis=1);balance=float(np.max(np.abs(dv-net)/tol[:,None]))
        passed=bool(np.all(v>0) and drift<=lim['maximum_relative_volume_drift'] and periodic<=lim['maximum_periodic_volume_difference'] and balance<=1.)
        if not passed or not data['checks']['passed']:issues.append('numeric gate '+sid+' '+name)
        duration=t[-1]-t[-count-1];mean=(q[-1]-q[-count-1])/duration
        if name!='baseline' and candidates[name]['restriction']['kind']=='closed':mean=np.insert(mean,candidates[name]['connection_index'],0.)
        if np.max(np.abs(mean-np.array(data['summary']['mean_connection_flow_m3_s'])))>1e-12:issues.append('flow summary '+sid+' '+name)
        p=np.array([prior.pressure(time,(values*1e6).tolist()) for time,values in zip(t[-count-1:],v[-count-1:])])*133.322387415
        ranges=np.column_stack((p.min(axis=0),p.max(axis=0)))
        if np.max(np.abs(ranges-np.array(data['summary']['sampled_pressure_range_pa'])))>1e-8:issues.append('pressure summary '+sid+' '+name)
        if (name=='baseline')!=(diff is None):issues.append('difference availability '+sid+' '+name)
        rows.append({'scenario':sid,'candidate':name,'relative_volume_drift':drift,'periodic_difference':periodic,'node_balance_tolerance_fraction':balance,'passed':passed})
    return {'schema':'circuit-mcp-audit-v1','passed':not issues and len(rows)==9,'issues':issues,'results_sha256':sha(root/'results.json'),
        'build_checks_sha256':sha(build),'audit_script_sha256':sha(Path(__file__)),'rows':rows}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--build',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    report=audit(a.input,a.build);a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(report,f,indent=2);f.write('\n')
    print(json.dumps({'passed':report['passed'],'issues':report['issues'],'cases':len(report['rows'])}));raise SystemExit(0 if report['passed'] else 2)
