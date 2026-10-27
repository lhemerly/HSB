#!/usr/bin/env python3
"""Validate one fixed refined accumulation window against the original gates."""
import argparse,csv,hashlib,json,math,resource,shutil,subprocess,time
from pathlib import Path
import validate_synthetic_shunt as prior
import validate_circuit_transfers as transfer

K=133.322387415e-6  # joules per mmHg ml
CHAMBERS={0:(.06,2.,.4,0.),3:(.05,.25,.2,.75),4:(.03,.8,.4,0.),7:(.05,.25,.2,.75)}
VASCULAR={1:(700.,1.5),2:(2500.,100.),5:(100.,5.),6:(400.,25.)}

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def read(path):
    with path.open() as f:return [[float(x) for x in row] for row in list(csv.reader(f))[1:]]
def elastance(t,params):
    lo,hi,active,offset=params;phase=(t/.8-offset)%1.
    if phase>=active:return lo,0.
    angle=math.pi*phase/active
    return lo+(hi-lo)*math.sin(angle)**2,(hi-lo)*math.pi/(active*.8)*math.sin(2*angle)
def storage(t,volumes):
    result=[0.]*8
    for i,(v0,c) in VASCULAR.items():result[i]=(volumes[i]-v0)**2/(2*c)*K
    for i,params in CHAMBERS.items():result[i]=.5*elastance(t,params)[0]*(volumes[i]-10.)**2*K
    return result
def rhs(t,state,scenario,candidate):
    n=8 if candidate=='closed' else 9;v=state[:8]
    p,q=prior.flows(t,v,scenario,candidate);q=q[:n]
    edges=prior.EDGES+([(0,4,0.,False)] if n==9 else [])
    d=[0.]*(16+n)
    for i,((a,b,_,_),flow) in enumerate(zip(edges,q)):
        d[a]-=flow;d[b]+=flow;d[8+i]=(p[a]-p[b])*flow*K
    for i,params in CHAMBERS.items():d[8+n+i]=.5*elastance(t,params)[1]*(v[i]-10.)**2*K
    return d
def reference(t0,volumes,scenario,candidate,substeps):
    n=8 if candidate=='closed' else 9;state=volumes[:]+[0.]*(n+8);out=[state[:]];dt=.004/substeps
    for sample in range(400):
        for step in range(substeps):
            t=t0+(sample*substeps+step)*dt
            k1=rhs(t,state,scenario,candidate)
            k2=rhs(t+dt/2,[x+dt*y/2 for x,y in zip(state,k1)],scenario,candidate)
            k3=rhs(t+dt/2,[x+dt*y/2 for x,y in zip(state,k2)],scenario,candidate)
            k4=rhs(t+dt,[x+dt*y for x,y in zip(state,k3)],scenario,candidate)
            state=[x+dt*(a+2*b+2*c+d)/6 for x,a,b,c,d in zip(state,k1,k2,k3,k4)]
        out.append(state[:])
    return out
def local_energy(rows,n):
    start=rows[0][9+n:9+2*n+8]
    return [[x-y for x,y in zip(row[9+n:9+2*n+8],start)] for row in rows]
def error(left,right,reference):
    maxima=[max(abs(row[i]) for row in reference) for i in range(len(reference[0]))]
    return max(abs(a-b)/(1e-8+1e-4*maxima[i]) for x,y in zip(left,right) for i,(a,b) in enumerate(zip(x,y)))
def energy_balance(rows,n):
    max_residual=0.;max_fraction=0.
    for a,b in zip(rows,rows[1:]):
        change=sum(b[9+2*n+8:])-sum(a[9+2*n+8:])
        work=sum(b[9+2*n:9+2*n+8])-sum(a[9+2*n:9+2*n+8])
        diss=sum(b[9+n:9+2*n])-sum(a[9+n:9+2*n])
        residual=abs(change-work+diss);tol=1e-9+1e-9*(abs(change)+abs(work)+abs(diss))
        max_residual=max(max_residual,residual);max_fraction=max(max_fraction,residual/tol)
    return max_residual,max_fraction
def monotonic(rows,n):
    return min(b[9+n+i]-a[9+n+i] for a,b in zip(rows,rows[1:]) for i in range(n))

def main(out,window):
    out.mkdir(parents=True,exist_ok=False);started=time.monotonic();deadline=started+1800
    oldroot=Path('data/circuit-integrated-transfers-v1');oldpath=oldroot/'results.json';auditpath=Path('data/circuit-integrated-transfers-audit-v1.json')
    old=json.loads(oldpath.read_text());audit=json.loads(auditpath.read_text())
    if not old['passed'] or not audit['passed'] or sha(oldpath)!=audit['results_sha256']:raise RuntimeError('prior campaign not verified')
    failedpath=Path('data/circuit-energy-v1/results.json');failed=json.loads(failedpath.read_text())
    if failed['passed'] or len(failed['runs'])!=9 or any(r['gates']['energy_balance'] for r in failed['runs']):raise RuntimeError('original failure not preserved')
    windowpath=Path('data/circuit-energy-windowed-v1/results.json');previous_window=json.loads(windowpath.read_text())
    if previous_window['passed'] or len(previous_window['runs'])!=9:raise RuntimeError('prior window failure not preserved')
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[Path('docs/circuit-energy-plan.md'),Path('docs/circuit-energy-window-plan.md'),Path('docs/circuit-energy-window-refinement-plan.md'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock'),script,
           Path('scripts/validate_synthetic_shunt.py'),Path('scripts/validate_circuit_transfers.py'),Path('scripts/validate_circuit_energy.py'),Path('scripts/validate_circuit_window_energy.py')]
    for name in ('hemo-core','hemo-solver-0d'):paths += [p for p in (Path('crates')/name).rglob('*') if p.is_file()]
    hashes={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    build=['cargo','+1.99.0','build','--offline','--locked','--release','-p','hemo-solver-0d','--example','synthetic_shunt']
    b=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=300)
    (out/'build.stdout').write_bytes(b.stdout);(out/'build.stderr').write_bytes(b.stderr)
    if b.returncode:raise RuntimeError('build failed')
    exe=out/'synthetic-shunt';shutil.copy2('target/release/examples/synthetic_shunt',exe)
    oldrows={(r['scenario'],r['candidate']):r for r in old['runs']};rows=[]
    for scenario in prior.SCENARIOS:
        for candidate in prior.CANDIDATES:
            n=8 if candidate=='closed' else 9;trajectories={};runs={}
            for precision in ('standard','refined'):
                name=f'{scenario}-{candidate}-{precision}';path=out/(name+'.csv')
                run=prior.execute([str(exe),scenario,candidate,precision,str(path),'window-'+window],out/(name+'.stdout'),out/(name+'.stderr'),deadline)
                run['trajectory_sha256']=sha(path) if path.exists() else None;run['diagnostics']=(out/(name+'.stderr')).read_text().strip();runs[precision]=run
                if run['exit_code']!=0 or not run['resource_passed']:break
                trajectories[precision]=read(path)
            if len(trajectories)!=2:
                rows.append({'scenario':scenario,'candidate':candidate,'runs':runs,'passed':False});continue
            s=trajectories['standard'];f=trajectories['refined'];oldcase=oldroot/f'{scenario}-{candidate}-standard.csv';oldrow=oldrows[(scenario,candidate)]
            if sha(oldcase)!=oldrow['runs']['standard']['trajectory_sha256']:raise RuntimeError('prior trajectory hash')
            previous=read(oldcase);v=[[x*1e6 for x in row[1:9]] for row in s[1:]];oldv=[[x*1e6 for x in row[1:9]] for row in previous[1:]]
            r1=reference(s[1][0],v[0],scenario,candidate,16);r2=reference(s[1][0],v[0],scenario,candidate,32)
            refpath=out/f'{scenario}-{candidate}-reference.json';refpath.write_text(json.dumps({'step_0_00025':r1,'step_0_000125':r2},separators=(',',':'))+'\n')
            rs1=[row[8:] for row in r1];rs2=[row[8:] for row in r2];energy=local_energy(s[1:],n);fine_energy=local_energy(f[1:],n)
            bal_s,frac_s=energy_balance(s,n);bal_f,frac_f=energy_balance(f,n)
            finite=all(math.isfinite(x) for row in s+f for x in row) and all(x>0 for row in s+f for x in row[1:9])
            shape=len(s)==len(f)==len(previous)==402 and all(len(row)==25+2*n for row in s+f)
            drift=max(abs(sum(row[1:9])/sum(s[0][1:9])-1.) for row in s+f)
            u_error=max(abs(a-b) for row in s[1:] for a,b in zip(row[9+2*n+8:],storage(row[0],[x*1e6 for x in row[1:9]])))
            gates={'shape_finite_positive':shape and finite,'total_volume':drift<=1e-9,'energy_balance':max(frac_s,frac_f)<=1.,
              'nonnegative_dissipation_increment':min(monotonic(s,n),monotonic(f,n))>=-1e-12,
              'archived_volume':transfer.scaled_volume_error(v,oldv)<=1.,'reference_refinement':error(rs1,rs2,rs2)<=1.,
              'standard_reference':error(energy,rs2,rs2)<=1.,'refined_reference':error(fine_energy,rs2,rs2)<=1.,
              'independent_storage':u_error<=1e-10,'resources':all(r['resource_passed'] for r in runs.values())}
            a,b=s[-201],s[-1];diss=sum(b[9+n:9+2*n])-sum(a[9+n:9+2*n]);work=sum(b[9+2*n:9+2*n+8])-sum(a[9+2*n:9+2*n+8]);change=sum(b[9+2*n+8:])-sum(a[9+2*n+8:])
            metrics={'max_energy_balance_residual_j':max(bal_s,bal_f),'max_energy_balance_tolerance_fraction':max(frac_s,frac_f),
              'independent_storage_error_j':u_error,'relative_total_volume_drift':drift,'archive_volume_tolerance_fraction':transfer.scaled_volume_error(v,oldv),
              'reference_refinement_tolerance_fraction':error(rs1,rs2,rs2),'standard_reference_tolerance_fraction':error(energy,rs2,rs2),
              'refined_reference_tolerance_fraction':error(fine_energy,rs2,rs2),'reference_sha256':sha(refpath),
              'cycle_activation_j':work,'cycle_dissipation_j':diss,'cycle_storage_change_j':change}
            rows.append({'scenario':scenario,'candidate':candidate,'runs':runs,'gates':gates,'metrics':metrics,'passed':all(gates.values())})
            print(json.dumps({'scenario':scenario,'candidate':candidate,'passed':all(gates.values()),'gates':gates,'balance_j':max(bal_s,bal_f)}),flush=True)
    source_unchanged=all(sha(Path(p))==h for p,h in hashes.items());output_bytes=sum(p.stat().st_size for p in out.rglob('*') if p.is_file())
    passed=len(rows)==9 and all(r['passed'] for r in rows) and source_unchanged and time.monotonic()<=deadline and output_bytes<=1024**3
    result={'schema':'circuit-energy-window-refinement-v1','passed':passed,'energy_pressure_scale_pa':100*133.322387415,'window_seconds':float(window),'failed_original_sha256':sha(failedpath),'failed_window_sha256':sha(windowpath),'source_sha256':hashes,
      'source_unchanged':source_unchanged,'prior_results_sha256':sha(oldpath),'prior_audit_sha256':sha(auditpath),'build_command':build,
      'binary_sha256':sha(exe),'build_stdout_sha256':sha(out/'build.stdout'),'build_stderr_sha256':sha(out/'build.stderr'),'runs':rows,
      'wall_s':time.monotonic()-started,'output_bytes':output_bytes,'audit_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');return passed

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('--window',choices=['0.05','0.025'],required=True);a=p.parse_args();raise SystemExit(0 if main(a.output,a.window) else 2)
