#!/usr/bin/env python3
"""Replay and independently audit the fixed synthetic directional comparison."""
import argparse
import json
import math
import shutil
import subprocess
import time
from pathlib import Path

import validate_synthetic_shunt as common

PLAN=Path('docs/circuit-directional-comparison-plan.md')
OLD=Path('data/circuit-http-v2')
AUDIT=Path('data/circuit-http-audit-v2.json')
MANIFEST=Path('examples/synthetic-circuit-http-manifest.json')


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    previous=json.loads((OLD/'results.json').read_text());audit=json.loads(AUDIT.read_text())
    assert previous['passed'] and audit['passed'] and audit['results_sha256']==common.sha(OLD/'results.json')
    old_path=OLD/'workflow/response-250000.json'
    assert common.sha(old_path)==previous['workflow_sha256']['response-250000.json']
    old=json.loads(old_path.read_text())['report'];manifest=json.loads(MANIFEST.read_text())
    assert manifest['plan']['integrator']['maximum_attempts']==250000
    manifest['include_directional_transfers']=True
    (out/'manifest.json').write_text(json.dumps(manifest,sort_keys=True,separators=(',',':'))+'\n')
    paths=[PLAN,Path('scripts/validate_directional_comparison.py'),Path('scripts/validate_synthetic_shunt.py'),
           Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),MANIFEST,
           Path('docs/openapi.json'),Path('docs/mcp-tools.json')]
    for crate in ('hemo-core','hemo-solver-0d','hemo-research','hemo-api','hemo-mcp'):
        paths += [p for p in (Path('crates')/crate).rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-research','--locked','--offline']
    proc=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=120,check=False)
    (out/'build.stdout').write_bytes(proc.stdout);(out/'build.stderr').write_bytes(proc.stderr)
    if proc.returncode:raise RuntimeError('build failed')
    exe=out/'hemo-research';shutil.copy2('target/release/hemo-research',exe)
    execution=common.execute([str(exe),'run',str(out/'manifest.json'),str(out/'bundle')],out/'run.stdout',out/'run.stderr',start+1800)
    if execution['exit_code']!=0:raise RuntimeError('bundle run failed')
    report=json.loads((out/'bundle/report.json').read_text());rows=[];issues=[]
    for si,(scenario,old_s) in enumerate(zip(report['scenarios'],old['scenarios'])):
        runs=[('baseline',scenario['baseline'],old_s['baseline'],None)]
        for ci,c in enumerate(scenario['candidates']):
            closed=manifest['candidates'][ci]['connection_index'] if manifest['candidates'][ci]['restriction']['kind']=='closed' else None
            runs.append((c['candidate_id'],c['outcome'],old_s['candidates'][ci]['outcome'],closed))
        for name,current,prior,closed in runs:
            label=scenario['scenario_id']+'/'+name
            if current['status']!='passed_numerical_checks' or prior['status']!='passed_numerical_checks':
                rows.append({'case':label,'status':current['status'],'error':current.get('error')});issues.append('run '+label);continue
            data=current['data'];before=prior['data'];tr=data['trajectory'];oldtr=before['trajectory'];direction=tr['directional'];summary=data['summary']
            f=direction['cumulative_forward_m3'];r=direction['cumulative_reverse_m3'];net=tr['cumulative_transfer_m3'];vol=tr['volumes_m3']
            edges=manifest['scenarios'][si]['connections'];mapped=[e for j,e in enumerate(edges) if j!=closed]
            n=len(vol[0]);count=len(tr['times_seconds']);samples=manifest['plan']['samples_per_cycle'];i0=count-1-samples
            duration=tr['times_seconds'][-1]-tr['times_seconds'][i0]
            max_net=0.;max_balance=0.;max_neg=0.;max_summary=0.
            for k in range(count):
                for e in range(len(mapped)):
                    max_net=max(max_net,abs((f[k][e]-r[k][e])-net[k][e]))
                if k:
                    delta=[0.]*n;mag=0.
                    for j,edge in enumerate(mapped):
                        q=net[k][j]-net[k-1][j];delta[edge['from']]-=q;delta[edge['to']]+=q;mag+=abs(q)
                        max_neg=max(max_neg,f[k-1][j]-f[k][j],r[k-1][j]-r[k][j])
                    tol=manifest['plan']['limits']['node_balance_absolute_m3']+manifest['plan']['limits']['node_balance_relative']*mag
                    max_balance=max(max_balance,max(abs(vol[k][j]-vol[k-1][j]-delta[j])/tol for j in range(n)))
            for j in range(len(edges)):
                idx=j-(1 if closed is not None and j>closed else 0)
                ef=0. if j==closed else (f[-1][idx]-f[i0][idx])/duration
                er=0. if j==closed else (r[-1][idx]-r[i0][idx])/duration
                max_summary=max(max_summary,abs(ef-summary['directional']['forward_m3_s'][j]),abs(er-summary['directional']['reverse_m3_s'][j]))
            volume=max(abs(a-b) for x,y in zip(vol,oldtr['volumes_m3']) for a,b in zip(x,y))
            flow=max(abs(a-b) for a,b in zip(summary['mean_connection_flow_m3_s'],before['summary']['mean_connection_flow_m3_s']))
            passed=(count==len(oldtr['times_seconds']) and tr['times_seconds']==oldtr['times_seconds'] and
                    math.isfinite(max_balance) and max_balance<=1 and max_net<=1e-16 and max_summary<=1e-16 and
                    volume<=1e-9 and flow<=1e-9 and data['checks']['directional_tolerance_fraction']<=1.)
            if not passed:issues.append('audit '+label)
            rows.append({'case':label,'status':current['status'],'passed':passed,'volume_max_difference_m3':volume,
                'mean_flow_max_difference_m3_s':flow,'net_reconstruction_max_m3':max_net,'node_balance_fraction':max_balance,
                'summary_reconstruction_max_m3_s':max_summary,'maximum_directional_decrease_m3':max_neg})
    if len(rows)!=9:issues.append('run count')
    if not execution['resource_passed'] or time.monotonic()-start>1800 or sum(p.stat().st_size for p in out.rglob('*') if p.is_file())>1024**3:issues.append('resources')
    assert all(common.sha(p)==h for p,h in hashes.items())
    result={'schema':'directional-comparison-verification-v1','passed':not issues,'issues':issues,'rows':rows,
      'source_sha256':hashes,'old_results_sha256':common.sha(OLD/'results.json'),'old_audit_sha256':common.sha(AUDIT),
      'old_response_sha256':common.sha(old_path),'binary_sha256':common.sha(exe),'execution':execution,
      'report_sha256':common.sha(out/'bundle/report.json'),'manifest_sha256':common.sha(out/'manifest.json'),
      'build_command':build,'wall_s':time.monotonic()-start,'patient_data':False,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'issues':issues,'rows':rows}),flush=True)
    return result['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
