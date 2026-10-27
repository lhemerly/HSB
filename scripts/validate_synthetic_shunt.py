#!/usr/bin/env python3
"""Synthetic circuit comparison and independently implemented terminal-cycle audit."""
import argparse, csv, hashlib, json, math, os, resource, shutil, signal, subprocess, time
from pathlib import Path

PERIOD=0.8
INITIAL=[93.,835.,3000.,90.,176.,175.,550.,130.]
SCENARIOS={'low':0.8,'nominal':1.,'high':1.2}
CANDIDATES={'baseline':0.5,'partial':2.,'closed':None}
EDGES=[(0,1,0.01,True),(1,2,None,False),(2,3,0.02,False),(3,4,0.005,True),
       (4,5,0.005,True),(5,6,0.1,False),(6,7,0.005,False),(7,0,0.005,True)]
def sha(path):
    with open(path,'rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()

def pressure(t,v):
    # Independent reference uses ml and mmHg throughout, rather than the SI solver.
    phase=(t/PERIOD)%1.; atrial=(t/PERIOD-0.75)%1.
    def e(p,active,lo,hi):
        return lo+(hi-lo)*(math.sin(math.pi*p/active)**2 if p<active else 0.)
    return [e(phase,.4,.06,2.)*(v[0]-10.),(v[1]-700.)/1.5,(v[2]-2500.)/100.,
            e(atrial,.2,.05,.25)*(v[3]-10.),e(phase,.4,.03,.8)*(v[4]-10.),
            (v[5]-100.)/5.,(v[6]-400.)/25.,e(atrial,.2,.05,.25)*(v[7]-10.)]

def flows(t,v,scenario,candidate):
    p=pressure(t,v); edges=[]
    for a,b,r,valve in EDGES:
        r=SCENARIOS[scenario] if r is None else r
        delta=p[a]-p[b];edges.append(delta/(r*1e4 if valve and delta<0. else r))
    r=CANDIDATES[candidate];edges.append((p[0]-p[4])/r if r is not None else 0.)
    return p,edges

def rhs(t,y,scenario,candidate):
    _,q=flows(t,y,scenario,candidate); deriv=[0.]*8
    for (a,b,_,_),f in zip(EDGES+[(0,4,0.,False)],q):
        deriv[a]-=f;deriv[b]+=f
    return deriv

def reference(t0,initial,scenario,candidate,substeps):
    dt=.004/substeps; y=initial[:]; out=[y[:]]
    for sample in range(400):
        for k in range(substeps):
            t=t0+(sample*substeps+k)*dt
            k1=rhs(t,y,scenario,candidate)
            k2=rhs(t+dt/2,[a+dt*b/2 for a,b in zip(y,k1)],scenario,candidate)
            k3=rhs(t+dt/2,[a+dt*b/2 for a,b in zip(y,k2)],scenario,candidate)
            k4=rhs(t+dt,[a+dt*b for a,b in zip(y,k3)],scenario,candidate)
            y=[a+dt*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,k1,k2,k3,k4)]
        out.append(y[:])
    return out

def max_normalized_error(a,b):
    return max(abs(x-y)/(.01+1e-4*max(abs(x),abs(y))) for row_a,row_b in zip(a,b) for x,y in zip(row_a,row_b))

def observable(times,states,scenario,candidate):
    pairs=[flows(t,y,scenario,candidate) for t,y in zip(times[-201:],states[-201:])]
    def mean(values): return sum((a+b)*.5*.004 for a,b in zip(values,values[1:]))/PERIOD
    qs=mean([q[1] for _,q in pairs]);qp=mean([q[5] for _,q in pairs]);shunt=mean([q[8] for _,q in pairs])
    return {'systemic_mean_ml_s':qs,'pulmonary_mean_ml_s':qp,'shunt_net_mean_ml_s':shunt,
       'pulmonary_systemic_ratio':qp/qs if qs else None,
       'lv_pressure_range_mmhg':[min(p[0] for p,_ in pairs),max(p[0] for p,_ in pairs)],
       'rv_pressure_range_mmhg':[min(p[4] for p,_ in pairs),max(p[4] for p,_ in pairs)]}

def execute(cmd,stdout,stderr,deadline):
    begin=time.monotonic();timeout=False
    with stdout.open('x') as o,stderr.open('x') as e:
        proc=subprocess.Popen(cmd,stdout=o,stderr=e,start_new_session=True)
        while True:
            pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
            if pid: proc.returncode=os.waitstatus_to_exitcode(status);break
            if time.monotonic()-begin>120 or time.monotonic()>deadline:
                timeout=True
                try:os.killpg(proc.pid,signal.SIGKILL)
                except ProcessLookupError:pass
            time.sleep(.01)
    return {'command':cmd,'exit_code':proc.returncode,'wall_s':time.monotonic()-begin,'peak_rss_kib':usage.ru_maxrss,
            'timed_out':timeout,'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr),
            'resource_passed':not timeout and usage.ru_maxrss<=2*1024*1024}

def main(out):
    out.mkdir(parents=True,exist_ok=False);started=time.monotonic();deadline=started+1800
    paths=[Path('docs/synthetic-shunt-comparison-plan.md'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock'),Path(__file__).resolve().relative_to(Path.cwd().resolve())]
    for crate in ('hemo-core','hemo-solver-0d'):
        paths += [p for p in (Path('crates')/crate).rglob('*') if p.is_file()]
    hashes={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    build=['cargo','+1.99.0','build','--offline','--locked','--release','-p','hemo-solver-0d','--example','synthetic_shunt']
    b=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=300)
    (out/'build.stdout').write_bytes(b.stdout);(out/'build.stderr').write_bytes(b.stderr)
    if b.returncode: raise RuntimeError('build failed')
    exe=out/'synthetic-shunt';shutil.copy2('target/release/examples/synthetic_shunt',exe)
    rows=[]
    for scenario in SCENARIOS:
        for candidate in CANDIDATES:
            runs={};trajectories={}
            for precision in ('standard','refined'):
                name=f'{scenario}-{candidate}-{precision}';path=out/(name+'.csv')
                row=execute([str(exe),scenario,candidate,precision,str(path)],out/(name+'.stdout'),out/(name+'.stderr'),deadline)
                row['diagnostics']=(out/(name+'.stderr')).read_text().strip();row['trajectory_sha256']=sha(path) if path.exists() else None;runs[precision]=row
                if row['exit_code']!=0 or not row['resource_passed']: break
                with path.open() as f: raw=list(csv.reader(f))[1:]
                trajectories[precision]=[[float(x) for x in r] for r in raw]
            if len(trajectories)!=2:
                rows.append({'scenario':scenario,'candidate':candidate,'runs':runs,'passed':False});continue
            standard=trajectories['standard'];refined=trajectories['refined'];times=[r[0] for r in standard[1:]]
            s=[[x*1e6 for x in r[1:]] for r in standard[1:]]; f=[[x*1e6 for x in r[1:]] for r in refined[1:]]
            reference_start=time.monotonic();r1=reference(times[0],s[0],scenario,candidate,8);r2=reference(times[0],s[0],scenario,candidate,16)
            refpath=out/(scenario+'-'+candidate+'-reference.json')
            refpath.write_text(json.dumps({'time_s':times,'step_0_0005_ml':r1,'step_0_00025_ml':r2},separators=(',',':'))+'\n')
            convergence=max(abs(a-b)/max(abs(a),abs(b),1.) for arow,brow in zip(s[:201],s[200:]) for a,b in zip(arow,brow))
            mass=max(abs(sum(v)/sum(INITIAL)-1.) for v in s)
            gates={'positive_finite':all(math.isfinite(x) and x>0 for v in s+f for x in v),
                   'volume_conservation':mass<=1e-9,'cycle_converged':convergence<=.005,
                   'solver_refinement':max_normalized_error(s[200:],f[200:])<=1.,
                   'reference_refinement':max_normalized_error(r1,r2)<=1.,
                   'reference_agreement':max_normalized_error(s,r2)<=1.,
                   'resource':all(v['resource_passed'] for v in runs.values())}
            metrics={'cycle_max_relative_difference':convergence,'max_relative_volume_drift':mass,
                'solver_refinement_tolerance_fraction':max_normalized_error(s[200:],f[200:]),
                'reference_refinement_tolerance_fraction':max_normalized_error(r1,r2),
                'reference_agreement_tolerance_fraction':max_normalized_error(s,r2),
                'reference_wall_s':time.monotonic()-reference_start,'reference_sha256':sha(refpath),'observables':observable(times,s,scenario,candidate)}
            rows.append({'scenario':scenario,'candidate':candidate,'runs':runs,'gates':gates,'metrics':metrics,'passed':all(gates.values())})
            print(json.dumps({'scenario':scenario,'candidate':candidate,'passed':all(gates.values()),'gates':gates,'cycle_error':convergence}),flush=True)
    comparisons={}
    for scenario in SCENARIOS:
        selected={r['candidate']:r for r in rows if r['scenario']==scenario}
        if len(selected)==3 and all(r['passed'] for r in selected.values()):
            base=selected['baseline']['metrics']['observables']; comparisons[scenario]={}
            for candidate in ('partial','closed'):
                value=selected[candidate]['metrics']['observables']
                comparisons[scenario][candidate]={k:value[k]-base[k] for k in ('systemic_mean_ml_s','pulmonary_mean_ml_s','shunt_net_mean_ml_s','pulmonary_systemic_ratio')}
    output_bytes=sum(p.stat().st_size for p in out.rglob('*') if p.is_file())
    sources_unchanged=all(sha(Path(p))==h for p,h in hashes.items())
    passed=len(rows)==9 and all(r['passed'] for r in rows) and len(comparisons)==3 and output_bytes<=1024**3 and time.monotonic()<=deadline and sources_unchanged
    result={'schema':'synthetic-shunt-comparison-v1','passed':passed,'plan_sha256':sha(Path('docs/synthetic-shunt-comparison-plan.md')),'source_sha256':hashes,
       'source_unchanged':sources_unchanged,'build_command':build,'build_stdout_sha256':sha(out/'build.stdout'),'build_stderr_sha256':sha(out/'build.stderr'),
       'binary_sha256':sha(exe),'runs':rows,'within_scenario_differences':comparisons,'output_bytes':output_bytes,'wall_s':time.monotonic()-started,
       'audit_process_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_acceptance':False,'patient_data':False}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');return passed

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
