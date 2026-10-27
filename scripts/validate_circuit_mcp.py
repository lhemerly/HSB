#!/usr/bin/env python3
"""Compare real in-process MCP stdio outcomes with the archived HTTP replay."""
import argparse,hashlib,json,shutil,subprocess,time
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
def main(out):
    out.mkdir(parents=True,exist_ok=False);started=time.monotonic();deadline=started+1800
    oldroot=Path('data/circuit-http-v2');oldpath=oldroot/'results.json';auditpath=Path('data/circuit-http-audit-v2.json')
    old=json.loads(oldpath.read_text());audit=json.loads(auditpath.read_text())
    if not old['passed'] or not audit['passed'] or sha(oldpath)!=audit['results_sha256']:raise RuntimeError('prior HTTP audit')
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('docs/circuit-mcp-plan.md'),
        Path('docs/mcp-tools.json'),Path('docs/openapi.json'),Path('examples/synthetic-circuit-http-manifest.json'),script,Path('scripts/validate_synthetic_shunt.py')]
    paths += [p for p in Path('crates').rglob('*') if p.is_file()]
    hashes={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    build=['cargo','+1.99.0','build','--release','-p','hemo-mcp','--example','research_stdio_comparison','--offline','--locked']
    b=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=300)
    (out/'build.stdout').write_bytes(b.stdout);(out/'build.stderr').write_bytes(b.stderr)
    if b.returncode:raise RuntimeError('build failed')
    exe=out/'research-stdio';shutil.copy2('target/release/examples/research_stdio_comparison',exe)
    folder=out/'workflow';execution=prior.execute([str(exe),str(folder)],out/'workflow.stdout',out/'workflow.stderr',deadline)
    if execution['exit_code']!=0:raise RuntimeError('stdio workflow failed')
    meta=json.loads((folder/'metadata.json').read_text());responses={};http={};checks={}
    for attempts in (200000,250000):
        response=json.loads((folder/f'response-{attempts}.json').read_text());httpfile=oldroot/'workflow'/f'response-{attempts}.json'
        if sha(httpfile)!=old['workflow_sha256'][httpfile.name]:raise RuntimeError('prior HTTP response hash')
        prior_http=json.loads(httpfile.read_text());result=response.get('result',{});structured=result.get('structuredContent',{})
        responses[attempts]=structured.get('data');http[attempts]=prior_http
        checks[f'envelope_{attempts}']=response.get('id')==(2 if attempts==200000 else 3) and result.get('isError') is False and structured.get('policy',{}).get('version')=='individual-cases-v1'
        checks[f'text_matches_structured_{attempts}']=json.loads(result['content'][0]['text'])==structured
        checks[f'equal_http_data_{attempts}']=responses[attempts]==http[attempts]
        checks[f'normalized_hash_{attempts}']=responses[attempts]['normalized_manifest_sha256']==sha(oldroot/'workflow'/f'normalized-{attempts}.json')
    control=lookup(responses[200000]['report']);actual=lookup(responses[250000]['report']);reference=lookup(http[250000]['report'])
    checks['control_failed_nominal']=control['nominal','baseline'][0]['status']=='failed'
    checks['control_differences_withheld']=all(control['nominal',c][1] is None for c in ('partial','closed'))
    checks['no_case_or_session']=meta['retained_cases']==0 and meta['sessions']==0
    checks['nine_cases']=len(actual)==9 and set(actual)==set(reference)
    checks['resource']=execution['resource_passed']
    rows=[]
    for key,(outcome,difference) in actual.items():
        old_outcome,old_difference=reference[key]
        if outcome['status']!='passed_numerical_checks' or old_outcome['status']!='passed_numerical_checks':
            rows.append({'scenario':key[0],'candidate':key[1],'passed':False,'status':outcome['status']});continue
        d=outcome['data'];r=old_outcome['data'];v=np.array(d['trajectory']['volumes_m3']);rv=np.array(r['trajectory']['volumes_m3']);q=np.array(d['trajectory']['cumulative_transfer_m3']);rq=np.array(r['trajectory']['cumulative_transfer_m3']);t=np.array(d['trajectory']['times_seconds'])
        volume=float(np.max(np.abs(v-rv)*1e6/(.01+1e-4*np.max(np.abs(rv)*1e6,axis=0))))
        local=(q[1:]-q[1])*1e6;rlocal=(rq[1:]-rq[1])*1e6
        transfer=float(np.max(np.abs(local-rlocal)/(.001+1e-4*np.max(np.abs(rlocal),axis=0))))
        summary=d['summary'];oldsummary=r['summary'];flow=float(np.max(np.abs(np.array(summary['mean_connection_flow_m3_s'])-oldsummary['mean_connection_flow_m3_s'])))
        pressure=float(np.max(np.abs(np.array(summary['sampled_pressure_range_pa'])-oldsummary['sampled_pressure_range_pa'])))
        independent=np.array([prior.pressure(time,(values*1e6).tolist()) for time,values in zip(t[-201:],v[-201:])])*133.322387415
        ranges=np.column_stack((independent.min(axis=0),independent.max(axis=0)))
        pressure_independent=float(np.max(np.abs(ranges-np.array(summary['sampled_pressure_range_pa']))))
        row_checks={'volume':volume<=1.,'transfer':transfer<=1.,'flow':flow<=1e-12,'pressure':pressure<=1e-8,'independent_pressure':pressure_independent<=1e-8,
            'difference':difference==old_difference,'times':bool(np.max(np.abs(t-np.array(r['trajectory']['times_seconds'])))<=1e-10),'numerical_pass':bool(d['checks']['passed'])}
        rows.append({'scenario':key[0],'candidate':key[1],'passed':all(row_checks.values()),'checks':row_checks,'volume_tolerance_fraction':volume,
            'transfer_tolerance_fraction':transfer,'flow_error_m3_s':flow,'pressure_error_pa':pressure,'independent_pressure_error_pa':pressure_independent})
        print(json.dumps({'scenario':key[0],'candidate':key[1],'passed':all(row_checks.values())}),flush=True)
    unchanged=all(sha(Path(p))==h for p,h in hashes.items());output_bytes=sum(p.stat().st_size for p in out.rglob('*') if p.is_file())
    passed=all(checks.values()) and len(rows)==9 and all(x['passed'] for x in rows) and unchanged and time.monotonic()<=deadline and output_bytes<=1024**3
    result={'schema':'circuit-mcp-validation-v1','passed':passed,'source_sha256':hashes,'source_unchanged':unchanged,'prior_http_results_sha256':sha(oldpath),'prior_http_audit_sha256':sha(auditpath),
        'build_command':build,'binary_sha256':sha(exe),'build_stdout_sha256':sha(out/'build.stdout'),'build_stderr_sha256':sha(out/'build.stderr'),
        'execution':execution,'workflow_sha256':{p.name:sha(p) for p in folder.iterdir() if p.is_file()},'checks':checks,'rows':rows,
        'wall_s':time.monotonic()-started,'output_bytes':output_bytes,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');return passed
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
