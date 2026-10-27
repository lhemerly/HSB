#!/usr/bin/env python3
"""Controlled, post-failure CPU initialization experiment; no acceptance claim."""
import argparse
import json
import math
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import benchmark_beltrami_flow as beltrami
import benchmark_direct_flow as common

PLAN = Path('docs/direct-flow-initialization-experiment-plan.md')
FAILED = Path('data/direct-flow-validation/beltrami-v1')
BINARY = Path('data/direct-flow-validation/pressure-diagnostic-v2/pressure_trace')
TRACE_RECORD = Path('data/direct-flow-validation/pressure-diagnostic-v2/diagnostic.json')
VARIANTS = ('control', 'stress', 'continuity', 'combined')
C = np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
              [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],
              [1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]], dtype=np.float64)
W = np.array([1/3]+[1/18]*6+[1/36]*12, dtype=np.float32).astype(np.float64)


def build_increments(n, steps):
    h, dt, k, nu, a = beltrami.H/n, .05/steps, 2*np.pi/beltrami.H, beltrami.NU, beltrami.A
    v, _ = beltrami.exact(n, 0.)
    angle = (np.arange(n)+.5)*2*np.pi/n
    z,y,x = np.meshgrid(angle,angle,angle,indexing='ij')
    grad = np.zeros((n,n,n,3,3))
    grad[...,0,1],grad[...,0,2] = -a*k*np.sin(y),a*k*np.cos(z)
    grad[...,1,0],grad[...,1,2] = a*k*np.cos(x),-a*k*np.sin(z)
    grad[...,2,0],grad[...,2,1] = -a*k*np.sin(x),a*k*np.cos(y)
    rho = 1.-1.5*(dt/h)**2*(np.sum(v*v,axis=-1)-3*a*a)
    grad_rho = -3*(dt/h)**2*np.einsum('...a,...ab->...b',v,grad)
    delta_v = -nu*grad_rho/rho[...,None]
    tau = .5+3*nu*dt/h**2
    stress = -3*(tau-1)*W*rho[...,None]*dt*np.einsum('qa,qb,...ab->...q',C,C,grad)
    continuity = 3*W*rho[...,None]*(dt/h)*np.einsum('qa,...a->...q',C,delta_v)
    # Exact moment identities have only quadrature-weight rounding residuals.
    for inc in (stress,continuity):
        assert np.max(np.abs(np.sum(inc,axis=-1))) < 1e-9
    assert np.max(np.abs(np.einsum('...q,qa->...a',stress,C))) < 1e-12
    return stress, continuity, float(np.max(np.linalg.norm(delta_v,axis=-1))),tau


def run(out):
    start=time.monotonic(); out.mkdir(parents=True,exist_ok=False)
    failed=json.loads((FAILED/'results.json').read_text())
    original_trace=json.loads(TRACE_RECORD.read_text())
    assert not failed['passed_all_declared_gates'] and common.sha(BINARY)==original_trace['binary_sha256']
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    sources=[PLAN,script,Path('scripts/benchmark_beltrami_flow.py'),Path('scripts/benchmark_direct_flow.py'),
             Path('docs/direct-flow-beltrami-plan.md'),Path('docs/direct-flow-pressure-diagnostic-plan.md')]
    source_hashes={str(p):common.sha(p) for p in sources}
    for p in sources:
        target=out/'sources'/p; target.parent.mkdir(parents=True,exist_ok=True); shutil.copyfile(p,target)
    exe=out/'pressure_trace'; shutil.copy2(BINARY,exe)
    cases=[(8,23),(16,91),(32,363)]
    old={r['name']:r for r in failed['runs']}
    contract={'schema':'hemo-beltrami-initialization-experiment-contract-v1','plan_sha256':common.sha(PLAN),
      'failed_results_sha256':common.sha(FAILED/'results.json'),'trace_record_sha256':common.sha(TRACE_RECORD),
      'binary_sha256':common.sha(exe),'source_sha256':source_hashes,'cases':cases,'variants':VARIANTS,
      'resource_limits':{'run_s':120,'campaign_s':1800,'output_bytes':1024**3},'exploratory':True}
    common.save(out/'contract.json',contract)
    runs=[]; failures=[]
    for n,steps in cases:
        old_dir=FAILED/f'beltrami-{n}-{steps}-cpu'; old_row=old[old_dir.name]
        assert common.sha(old_dir/'initial.f32')==old_row['output_sha256']['initial.f32']
        base=np.fromfile(old_dir/'initial.f32',dtype='<f4').reshape(n,n,n,19)
        stress,continuity,max_delta_v,tau=build_increments(n,steps)
        for variant in VARIANTS:
            assert time.monotonic()-start < 1800 and common.disk_bytes(out)<1024**3
            work=out/f'{variant}-{n}'; work.mkdir(); initial=work/'initial.f32'
            inc={'control':0.,'stress':stress,'continuity':continuity,'combined':stress+continuity}[variant]
            candidate=(base.astype(np.float64)+inc).astype('<f4')
            assert np.isfinite(candidate).all() and np.min(candidate)>0
            candidate.tofile(initial)
            diff=candidate.astype(np.float64)-base.astype(np.float64)
            moment_mass=float(np.max(np.abs(np.sum(diff,axis=-1))))
            moment_velocity=float(np.max(np.linalg.norm(np.einsum('...q,qa->...a',diff,C),axis=-1))*beltrami.H/n/(.05/steps))
            target=work/'trace'; cmd=[str(exe),str(initial),str(n),str(steps),str(target)]
            before=time.monotonic()
            try:
                proc=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=120,check=False)
                (work/'stdout').write_bytes(proc.stdout); (work/'stderr').write_bytes(proc.stderr)
                if proc.returncode: raise RuntimeError(f'trace exit {proc.returncode}')
                trace=json.loads((target/'trace.json').read_text()); frames=[]
                for frame in trace['frames']:
                    u=np.fromfile(target/frame['velocity'],dtype='<f8').reshape(n,n,n,3)
                    density=np.fromfile(target/frame['density'],dtype='<f8').reshape(n,n,n)
                    ref_v,ref_p=beltrami.exact(n,frame['time_s'])
                    p=((beltrami.H/n)/(.05/steps))**2/3*(density-np.mean(density))
                    frames.append({'step':frame['step'],'time_s':frame['time_s'],
                      'velocity_relative_l2':float(np.linalg.norm(u-ref_v)/np.linalg.norm(ref_v)),
                      'pressure_relative_l2':float(np.linalg.norm(p-ref_p)/np.linalg.norm(ref_p)),
                      'pressure_projection':float(np.sum(p*ref_p)/np.sum(ref_p*ref_p))})
                final=trace['frames'][-1]; replay={}
                if variant=='control':
                    replay={'initial':common.sha(initial)==old_row['output_sha256']['initial.f32'],
                            'velocity':common.sha(target/final['velocity'])==old_row['output_sha256']['velocity.f64'],
                            'density':common.sha(target/final['density'])==old_row['output_sha256']['density.f64']}
                    assert all(replay.values()),replay
                runs.append({'n':n,'steps':steps,'variant':variant,'status':'completed',
                  'elapsed_s':time.monotonic()-before,'command':cmd,'initial_sha256':common.sha(initial),
                  'initial_population_min':float(np.min(candidate)),'max_f32_mass_increment':moment_mass,
                  'max_f32_momentum_increment_m_s':moment_velocity,'continuity_delta_v_max_m_s':max_delta_v,
                  'tau':tau,'control_replay':replay,'frames':frames})
            except Exception as e:
                failures.append({'n':n,'variant':variant,'error':repr(e)})
                (work/'experiment-failure.txt').write_text(repr(e)+'\n')
            print(json.dumps({'n':n,'variant':variant,'completed':len(failures)==0}),flush=True)
    summaries={}
    for variant in VARIANTS:
        rs=[r for r in runs if r['variant']==variant]
        if len(rs)!=3: continue
        ps=[r['frames'][-1]['pressure_relative_l2'] for r in rs]
        vs=[r['frames'][-1]['velocity_relative_l2'] for r in rs]
        summaries[variant]={'pressure_relative_l2':ps,'velocity_relative_l2':vs,
                            'pressure_monotone':ps[0]>ps[1]>ps[2],
                            'velocity_monotone_and_ratio':vs[0]>vs[1]>vs[2] and vs[0]/vs[1]>=1.25 and vs[1]/vs[2]>=1.25}
    outputs={str(p.relative_to(out)):common.sha(p) for p in sorted(out.rglob('*')) if p.is_file()}
    result={'schema':'hemo-beltrami-initialization-experiment-v1','complete':len(runs)==12 and not failures,
      'exploratory_after_benchmark_failure':True,'original_benchmark_passed':False,'acceptance_claim':False,
      'contract_sha256':common.sha(out/'contract.json'),'source_sha256':source_hashes,'runs':runs,'summaries':summaries,
      'failures':failures,'output_sha256':outputs,'wall_seconds':time.monotonic()-start}
    common.save(out/'summary.json',result)
    print(json.dumps({'complete':result['complete'],'summaries':summaries,'failures':failures}),flush=True)
    return result['complete']


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__); parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args(); sys.exit(0 if run(args.output) else 2)
