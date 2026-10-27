#!/usr/bin/env python3
"""Validate signed ODE-integrated edge transfers on the archived synthetic cases."""
import argparse,csv,hashlib,json,math,resource,shutil,subprocess,time
from pathlib import Path
import validate_synthetic_shunt as prior

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()

def augmented_rhs(t,state,scenario,candidate):
    n=8 if candidate=='closed' else 9
    _,flows=prior.flows(t,state[:8],scenario,candidate);flows=flows[:n]
    edges=prior.EDGES+([(0,4,0.,False)] if n==9 else [])
    derivative=[0.]*(8+n)
    for i,((a,b,_,_),q) in enumerate(zip(edges,flows)):
        derivative[a]-=q;derivative[b]+=q;derivative[8+i]=q
    return derivative

def reference(t0,volumes,scenario,candidate,substeps):
    n=8 if candidate=='closed' else 9
    state=volumes[:]+[0.]*n;dt=.004/substeps;out=[state[:]]
    for sample in range(400):
        for step in range(substeps):
            t=t0+(sample*substeps+step)*dt
            k1=augmented_rhs(t,state,scenario,candidate)
            k2=augmented_rhs(t+dt/2,[x+dt*y/2 for x,y in zip(state,k1)],scenario,candidate)
            k3=augmented_rhs(t+dt/2,[x+dt*y/2 for x,y in zip(state,k2)],scenario,candidate)
            k4=augmented_rhs(t+dt,[x+dt*y for x,y in zip(state,k3)],scenario,candidate)
            state=[x+dt*(a+2*b+2*c+d)/6 for x,a,b,c,d in zip(state,k1,k2,k3,k4)]
        out.append(state[:])
    return out

def read(path):
    with path.open() as f: return [[float(x) for x in r] for r in list(csv.reader(f))[1:]]

def scaled_volume_error(left,right):
    return max(abs(a-b)/(.01+1e-4*max(abs(a),abs(b))) for la,rb in zip(left,right) for a,b in zip(la,rb))

def scaled_transfer_error(left,right):
    n=len(left[0]);maxima=[max(abs(row[i]) for row in right) for i in range(n)]
    return max(abs(a-b)/(.001+1e-4*maxima[i]) for la,rb in zip(left,right) for i,(a,b) in enumerate(zip(la,rb)))

def local_transfers(rows):
    start=rows[0][9:]
    return [[(x-b)*1e6 for x,b in zip(row[9:],start)] for row in rows]

def node_balances(rows,edges):
    worst=0.; worst_residual=0.
    for before,after in zip(rows,rows[1:]):
        transfer=[(x-y)*1e6 for x,y in zip(after[9:],before[9:])]
        expected=[0.]*8
        for (a,b,_,_),x in zip(edges,transfer): expected[a]-=x;expected[b]+=x
        tolerance=1e-7+1e-10*sum(abs(x) for x in transfer)
        for j in range(8):
            residual=abs((after[j+1]-before[j+1])*1e6-expected[j])
            worst=max(worst,residual/tolerance);worst_residual=max(worst_residual,residual)
    return worst,worst_residual

def main(out):
    out.mkdir(parents=True,exist_ok=False);started=time.monotonic();deadline=started+1800
    prior_root=Path('data/synthetic-shunt-comparison-v1');prior_result=prior_root/'results.json';prior_audit=Path('data/synthetic-shunt-comparison-audit-v1.json')
    old=json.loads(prior_result.read_text());audit=json.loads(prior_audit.read_text())
    if not old['passed'] or not audit['passed'] or sha(prior_result)!=audit['results_sha256']:raise RuntimeError('prior campaign not verified')
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[Path('docs/circuit-integrated-transfers-plan.md'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock'),script,Path('scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d'):paths += [p for p in (Path('crates')/name).rglob('*') if p.is_file()]
    hashes={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--offline','--locked','--release','-p','hemo-solver-0d','--example','synthetic_shunt']
    b=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=300)
    (out/'build.stdout').write_bytes(b.stdout);(out/'build.stderr').write_bytes(b.stderr)
    if b.returncode:raise RuntimeError('build failed')
    exe=out/'synthetic-shunt';shutil.copy2('target/release/examples/synthetic_shunt',exe)
    oldrows={(r['scenario'],r['candidate']):r for r in old['runs']};rows=[]
    for scenario in prior.SCENARIOS:
        for candidate in prior.CANDIDATES:
            trajectories={};runs={}
            for precision in ('standard','refined'):
                name=f'{scenario}-{candidate}-{precision}';path=out/(name+'.csv')
                run=prior.execute([str(exe),scenario,candidate,precision,str(path),'transfers'],out/(name+'.stdout'),out/(name+'.stderr'),deadline)
                run['trajectory_sha256']=sha(path) if path.exists() else None;run['diagnostics']=(out/(name+'.stderr')).read_text().strip();runs[precision]=run
                if run['exit_code']!=0 or not run['resource_passed']:break
                trajectories[precision]=read(path)
            if len(trajectories)!=2:
                rows.append({'scenario':scenario,'candidate':candidate,'runs':runs,'passed':False});continue
            s=trajectories['standard'];f=trajectories['refined'];n=8 if candidate=='closed' else 9
            oldpath=prior_root/f'{scenario}-{candidate}-standard.csv';oldrow=oldrows[(scenario,candidate)]
            if sha(oldpath)!=oldrow['runs']['standard']['trajectory_sha256']:raise RuntimeError('prior trajectory hash')
            saved=read(oldpath);oldvol=[[x*1e6 for x in row[1:9]] for row in saved[1:]]
            s_vol=[[x*1e6 for x in row[1:9]] for row in s[1:]];f_vol=[[x*1e6 for x in row[1:9]] for row in f[1:]]
            reference_start=time.monotonic()
            r1=reference(s[1][0],s_vol[0],scenario,candidate,16);r2=reference(s[1][0],s_vol[0],scenario,candidate,32)
            refpath=out/f'{scenario}-{candidate}-reference.json';refpath.write_text(json.dumps({'step_0_00025':r1,'step_0_000125':r2},separators=(',',':'))+'\n')
            q=local_transfers(s[1:]);fq=local_transfers(f[1:]);rq1=[r[8:] for r in r1];rq2=[r[8:] for r in r2]
            edges=prior.EDGES+([(0,4,0.,False)] if n==9 else [])
            balance,balance_ml=node_balances(s,edges)
            drift=max(abs(sum(v)/sum(prior.INITIAL)-1.) for v in s_vol)
            cycle=max(abs(a-b)/max(abs(a),abs(b),1.) for la,rb in zip(s_vol[:201],s_vol[200:]) for a,b in zip(la,rb))
            shape=len(s)==len(f)==len(saved)==402 and all(len(row)==9+n for row in s+f)
            values=all(math.isfinite(v) for row in s+f for v in row) and all(v>0. for row in s_vol+f_vol for v in row)
            checks={'shape_and_finite_positive':shape and values,'volume_conservation':drift<=1e-9,'periodic':cycle<=.005,
                'node_balance':balance<=1.,'archived_volume_agreement':scaled_volume_error(s_vol,oldvol)<=1.,
                'volume_refinement':scaled_volume_error(s_vol,f_vol)<=1.,'transfer_refinement':scaled_transfer_error(q,fq)<=1.,
                'reference_refinement':scaled_transfer_error(rq1,rq2)<=1.,'reference_agreement':scaled_transfer_error(q,rq2)<=1.,
                'resource':all(x['resource_passed'] for x in runs.values())}
            cycle_transfer=[a-b for a,b in zip(q[-1],q[-201])];sys=cycle_transfer[1]/.8;pul=cycle_transfer[5]/.8;shunt=cycle_transfer[8]/.8 if n==9 else 0.
            previous=oldrow['metrics']['observables']
            metrics={'max_node_balance_tolerance_fraction':balance,'max_node_balance_residual_ml':balance_ml,'volume_drift':drift,'cycle_difference':cycle,
                'archived_volume_tolerance_fraction':scaled_volume_error(s_vol,oldvol),'volume_refinement_tolerance_fraction':scaled_volume_error(s_vol,f_vol),
                'transfer_refinement_tolerance_fraction':scaled_transfer_error(q,fq),'reference_refinement_tolerance_fraction':scaled_transfer_error(rq1,rq2),
                'reference_agreement_tolerance_fraction':scaled_transfer_error(q,rq2),'reference_wall_s':time.monotonic()-reference_start,'reference_sha256':sha(refpath),
                'cycle_edge_transfer_ml':cycle_transfer,'systemic_mean_ml_s':sys,'pulmonary_mean_ml_s':pul,'shunt_mean_ml_s':shunt,
                'pulmonary_minus_systemic_minus_shunt_ml_s':pul-sys-shunt,
                'difference_from_4ms_trapezoid_ml_s':[sys-previous['systemic_mean_ml_s'],pul-previous['pulmonary_mean_ml_s'],shunt-previous['shunt_net_mean_ml_s']]}
            rows.append({'scenario':scenario,'candidate':candidate,'runs':runs,'gates':checks,'metrics':metrics,'passed':all(checks.values())})
            print(json.dumps({'scenario':scenario,'candidate':candidate,'passed':all(checks.values()),'gates':checks,'node_residual_ml':balance_ml}),flush=True)
    source_unchanged=all(sha(Path(p))==h for p,h in hashes.items());output_bytes=sum(p.stat().st_size for p in out.rglob('*') if p.is_file())
    passed=len(rows)==9 and all(r['passed'] for r in rows) and source_unchanged and time.monotonic()<=deadline and output_bytes<=1024**3
    report={'schema':'circuit-integrated-transfer-validation-v1','passed':passed,'source_sha256':hashes,'source_unchanged':source_unchanged,
        'prior_results_sha256':sha(prior_result),'prior_audit_sha256':sha(prior_audit),'build_command':build,'binary_sha256':sha(exe),
        'build_stdout_sha256':sha(out/'build.stdout'),'build_stderr_sha256':sha(out/'build.stderr'),'runs':rows,'wall_s':time.monotonic()-started,
        'output_bytes':output_bytes,'audit_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(report,indent=2)+'\n');return passed

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
