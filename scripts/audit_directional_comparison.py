#!/usr/bin/env python3
"""Audit the saved directional comparison without invoking its solver."""
import argparse
import hashlib
import json
import math
from pathlib import Path


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def audit(root):
    record=json.loads((root/'results.json').read_text());manifest=json.loads((root/'manifest.json').read_text())
    report=json.loads((root/'bundle/report.json').read_text());issues=[];rows=[]
    if not record['passed'] or sha(root/'bundle/report.json')!=record['report_sha256'] or sha(root/'manifest.json')!=record['manifest_sha256']:issues.append('campaign artifact hash')
    for p,h in record['source_sha256'].items():
        if sha(root/'sources'/p)!=h or sha(Path(p))!=h:issues.append('source '+p)
    if not manifest['include_directional_transfers'] or len(report['scenarios'])!=len(manifest['scenarios']):issues.append('manifest')
    for scenario,model in zip(report['scenarios'],manifest['scenarios']):
        base=scenario['baseline'];entries=[('baseline',base,None,None)]
        for case,action in zip(scenario['candidates'],manifest['candidates']):
            closed=action['connection_index'] if action['restriction']['kind']=='closed' else None
            entries.append((case['candidate_id'],case['outcome'],closed,case['difference']))
        for name,outcome,closed,difference in entries:
            label=scenario['scenario_id']+'/'+name
            if outcome['status']!='passed_numerical_checks':issues.append('run '+label);continue
            data=outcome['data'];t=data['trajectory'];f=t['directional']['cumulative_forward_m3'];r=t['directional']['cumulative_reverse_m3'];q=t['cumulative_transfer_m3'];v=t['volumes_m3'];times=t['times_seconds'];m=len(model['connections']);nodes=len(v[0]);edges=[e for j,e in enumerate(model['connections']) if j!=closed]
            if not (len(times)==len(v)==len(f)==len(r)==len(q) and all(len(a)==len(edges) for a in f+r+q)):issues.append('shape '+label);continue
            frac=0.;directional_frac=0.;net_error=0.
            for k in range(1,len(times)):
                node=[0.]*nodes;mag=0.
                for j,e in enumerate(edges):
                    net_error=max(net_error,abs(q[k][j]-(f[k][j]-r[k][j])))
                    dq=q[k][j]-q[k-1][j];node[e['from']]-=dq;node[e['to']]+=dq;mag+=abs(dq)
                tol=manifest['plan']['limits']['node_balance_absolute_m3']+manifest['plan']['limits']['node_balance_relative']*mag
                frac=max(frac,max(abs(v[k][j]-v[k-1][j]-node[j])/tol for j in range(nodes)))
                directional_frac=max(directional_frac,max([0.]+[(a[k-1][j]-a[k][j])/tol for a in (f,r) for j in range(len(edges))]))
            j0=len(times)-1-manifest['plan']['samples_per_cycle'];dt=times[-1]-times[j0];means=data['summary']['directional'];meanerr=0.
            for j in range(m):
                index=j-(1 if closed is not None and j>closed else 0)
                expected_f=0. if j==closed else (f[-1][index]-f[j0][index])/dt
                expected_r=0. if j==closed else (r[-1][index]-r[j0][index])/dt
                meanerr=max(meanerr,abs(expected_f-means['forward_m3_s'][j]),abs(expected_r-means['reverse_m3_s'][j]))
            if difference is not None:
                b=base['data']['summary']['directional'];d=difference['directional']
                for axis in ('forward_m3_s','reverse_m3_s'):
                    meanerr=max(meanerr,max(abs(x-(y-z)) for x,y,z in zip(d[axis],means[axis],b[axis])))
            if not math.isfinite(frac) or frac>1 or directional_frac>1 or net_error>1e-16 or meanerr>1e-16:issues.append('arithmetic '+label)
            if abs(directional_frac-data['checks']['directional_tolerance_fraction'])>1e-9:issues.append('directional gate '+label)
            rows.append({'case':label,'node_balance_fraction':frac,'directional_tolerance_fraction':directional_frac,'net_max_m3':net_error,'means_and_difference_max_m3_s':meanerr})
    return {'schema':'directional-comparison-audit-v1','passed':not issues and len(rows)==9,'issues':issues,
            'results_sha256':sha(root/'results.json'),'audit_script_sha256':sha(Path(__file__)),'rows':rows,'clinical_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    result=audit(a.input)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues']}),flush=True)
    raise SystemExit(0 if result['passed'] else 2)
