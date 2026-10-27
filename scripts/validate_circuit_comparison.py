#!/usr/bin/env python3
"""Independently audit the reusable 0D comparison against archived synthetic cases."""
import argparse,csv,hashlib,json,math,resource,shutil,subprocess,time
from pathlib import Path
import numpy as np
import validate_synthetic_shunt as prior

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(path):
    with open(path) as f:return np.array([[float(x) for x in row] for row in list(csv.reader(f))[1:]])

def main(out):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic();deadline=start+1800
    oldroot=Path('data/circuit-integrated-transfers-v1');oldpath=oldroot/'results.json';auditpath=Path('data/circuit-integrated-transfers-audit-v1.json')
    old=json.loads(oldpath.read_text());audit=json.loads(auditpath.read_text())
    if not old['passed'] or not audit['passed'] or sha(oldpath)!=audit['results_sha256']:raise RuntimeError('archived transfer audit failed')
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[Path('docs/circuit-comparison-plan.md'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock'),script,Path('scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d'):paths += [p for p in (Path('crates')/name).rglob('*') if p.is_file()]
    hashes={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--offline','--locked','--release','-p','hemo-solver-0d','--example','synthetic_comparison']
    b=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=300)
    (out/'build.stdout').write_bytes(b.stdout);(out/'build.stderr').write_bytes(b.stderr)
    if b.returncode:raise RuntimeError('build failed')
    exe=out/'synthetic-comparison';shutil.copy2('target/release/examples/synthetic_comparison',exe)
    folder=out/'comparison';execution=prior.execute([str(exe),str(folder)],out/'comparison.stdout',out/'comparison.stderr',deadline)
    if execution['exit_code']!=0:raise RuntimeError('comparison runner failed')
    with (folder/'runs.csv').open() as f:meta=list(csv.DictReader(f))
    with (folder/'summary.csv').open() as f:summary=list(csv.DictReader(f))
    indexed={(r['scenario'],r['candidate'],r['kind'],int(r['index'])):r for r in summary}
    oldrows={(r['scenario'],r['candidate']):r for r in old['runs']};rows=[]
    for meta_row in meta:
        scenario=meta_row['scenario'];candidate=meta_row['candidate'];n=8 if candidate=='closed' else 9
        trace=read(folder/f'{scenario}-{candidate}.csv');source=oldroot/f'{scenario}-{candidate}-standard.csv';oldrow=oldrows[(scenario,candidate)]
        if sha(source)!=oldrow['runs']['standard']['trajectory_sha256']:raise RuntimeError('archived case hash')
        archived=read(source)
        volume_error=float(np.max(np.abs((trace[:,1:9]-archived[:,1:9])*1e6)/(.01+1e-4*np.max(np.abs(archived[:,1:9])*1e6,axis=0))))
        actual=(trace[1:,9:]-trace[1,9:])*1e6;reference=(archived[1:,9:]-archived[1,9:])*1e6
        transfer_error=float(np.max(np.abs(actual-reference)/(.001+1e-4*np.max(np.abs(reference),axis=0))))
        same_initial=bool(np.array_equal(trace[0,1:9],archived[0,1:9]));sample_times=float(np.max(np.abs(trace[:,0]-archived[:,0])))
        duration=trace[-1,0]-trace[-201,0];flow=(trace[-1,9:]-trace[-201,9:])/duration
        if candidate=='closed':flow=np.append(flow,0.)
        pressures=np.array([prior.pressure(row[0],(row[1:9]*1e6).tolist()) for row in trace[-201:]])*133.322387415
        ranges=np.column_stack((np.min(pressures,axis=0),np.max(pressures,axis=0)))
        flow_error=max(abs(float(indexed[scenario,candidate,'flow',i]['low'])-float(q)) for i,q in enumerate(flow))
        pressure_error=max(max(abs(float(indexed[scenario,candidate,'pressure',i]['low'])-r[0]),abs(float(indexed[scenario,candidate,'pressure',i]['high'])-r[1])) for i,r in enumerate(ranges))
        delta_flow=0.;delta_pressure=0.;delta_volume=0.
        if candidate!='baseline':
            for i,q in enumerate(flow):
                baseline=float(indexed[scenario,'baseline','flow',i]['low']);reported=float(indexed[scenario,candidate,'flow',i]['delta_low'])
                delta_flow=max(delta_flow,abs(reported-(q-baseline)))
            for i,p in enumerate(ranges):
                baseline=indexed[scenario,'baseline','pressure',i];reported=indexed[scenario,candidate,'pressure',i]
                delta_pressure=max(delta_pressure,abs(float(reported['delta_low'])-(p[0]-float(baseline['low']))),abs(float(reported['delta_high'])-(p[1]-float(baseline['high']))))
                basevol=float(indexed[scenario,'baseline','volume',i]['low']);reportedvol=float(indexed[scenario,candidate,'volume',i]['delta_low'])
                delta_volume=max(delta_volume,abs(reportedvol-(trace[-1,1+i]-basevol)))
        checks={'numerical_pass':meta_row['status']=='passed','same_initial':same_initial,'same_output_times':sample_times<=1e-10,
                'archived_volumes':volume_error<=1.,'archived_transfer':transfer_error<=1.,
                'flow_reconstruction':flow_error<=1e-12,'pressure_reconstruction':pressure_error<=1e-8,
                'flow_delta':delta_flow<=1e-12,'pressure_delta':delta_pressure<=1e-8,'volume_delta':delta_volume<=1e-15,
                'closed_zero':candidate!='closed' or float(indexed[scenario,candidate,'flow',8]['low'])==0.}
        checks={key:bool(value) for key,value in checks.items()}
        rows.append({'scenario':scenario,'candidate':candidate,'passed':all(checks.values()),'checks':checks,'archived_volume_tolerance_fraction':volume_error,
            'archived_transfer_tolerance_fraction':transfer_error,'max_flow_error_m3_s':flow_error,'max_pressure_error_pa':pressure_error,
            'max_flow_delta_error_m3_s':delta_flow,'max_pressure_delta_error_pa':delta_pressure,'max_volume_delta_error_m3':delta_volume,
            'trace_sha256':sha(folder/f'{scenario}-{candidate}.csv'),'archived_trace_sha256':sha(source)})
        print(json.dumps({'scenario':scenario,'candidate':candidate,'passed':all(checks.values()),'volume_tolerance_fraction':volume_error,'transfer_tolerance_fraction':transfer_error}),flush=True)
    output_bytes=sum(p.stat().st_size for p in out.rglob('*') if p.is_file());unchanged=all(sha(Path(p))==h for p,h in hashes.items())
    passed=len(rows)==9 and all(r['passed'] for r in rows) and execution['resource_passed'] and unchanged and time.monotonic()<=deadline and output_bytes<=1024**3
    result={'schema':'circuit-comparison-validation-v1','passed':passed,'source_sha256':hashes,'source_unchanged':unchanged,
        'prior_results_sha256':sha(oldpath),'prior_audit_sha256':sha(auditpath),'build_command':build,'binary_sha256':sha(exe),
        'build_stdout_sha256':sha(out/'build.stdout'),'build_stderr_sha256':sha(out/'build.stderr'),'execution':execution,
        'runs_csv_sha256':sha(folder/'runs.csv'),'summary_csv_sha256':sha(folder/'summary.csv'),'rows':rows,
        'wall_s':time.monotonic()-start,'output_bytes':output_bytes,'audit_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');return passed

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
