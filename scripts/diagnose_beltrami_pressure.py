#!/usr/bin/env python3
"""Exploratory, CPU-only pressure trace of the frozen failed Beltrami case."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time

import numpy as np

PLAN=Path('docs/direct-flow-pressure-diagnostic-plan.md')
PLAN_SHA='7c728e5c9d081373054199b48806349749d7b63284274303afad423f5c561ca8'
FAILED=Path('data/direct-flow-validation/beltrami-v1')
AUDIT=Path('data/direct-flow-validation/beltrami-audit-v1/audit.json')
H,RHO,NU,A=.004,1060.,.004/1060.,.005


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def save(path,obj):
    with path.open('x') as f:json.dump(obj,f,indent=2,allow_nan=False);f.write('\n')


def reference(n,t):
    angle=(np.arange(n)+.5)*2*np.pi/n
    z,y,x=np.meshgrid(angle,angle,angle,indexing='ij')
    u=A*np.exp(-NU*(2*np.pi/H)**2*t)*np.stack([
        np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)],axis=-1)
    speed=np.sum(u*u,axis=-1)
    return u,-.5*RHO*(speed-speed.mean())


def main(out,binary):
    assert sha(PLAN)==PLAN_SHA, 'diagnostic plan changed'
    out.mkdir(parents=True,exist_ok=False);started=time.monotonic()
    failed=json.loads((FAILED/'results.json').read_text()); audit=json.loads(AUDIT.read_text())
    assert not failed['passed_all_declared_gates'] and audit['audit_passed'] and not audit['benchmark_passed']
    assert sha(FAILED/'results.json')==audit['results_sha256']
    for p,h in failed['source_sha256'].items():assert sha(FAILED/'sources'/p)==h
    # Only the numerical kernel must still match; examples, tests and benchmark
    # drivers can evolve without invalidating the frozen failed experiment.
    for p in ['crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/gpu.rs',
              'crates/hemo-solver-3d/src/step.wgsl']:
        assert sha(p)==failed['source_sha256'][p]
    paths=[Path(__file__).resolve().relative_to(Path.cwd().resolve()),PLAN,Path('Cargo.toml'),Path('Cargo.lock')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    sources={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    exe=out/'pressure_trace';shutil.copy2(binary,exe);binary_hash=sha(exe)
    common={'schema':'hemo-beltrami-pressure-diagnostic-contract-v1','plan_sha256':PLAN_SHA,
            'failed_benchmark_sha256':sha(FAILED/'results.json'),'failed_audit_sha256':sha(AUDIT),
            'source_sha256':sources,'binary_sha256':binary_hash,'cases':[8,16,32],
            'exploratory_after_failure':True,'changes_benchmark_gate':False,'upload_or_publication':False}
    save(out/'contract.json',common)
    summaries=[];all_rows=[];runs=[]
    for n,steps in [(8,23),(16,91),(32,363)]:
        name=f'beltrami-{n}-{steps}-cpu';old=FAILED/name
        old_report=json.loads((old/'report.json').read_text())
        old_row=next(r for r in failed['runs'] if r['name']==name)
        assert sha(old/'initial.f32')==old_row['output_sha256']['initial.f32']
        target=out/str(n);command=[str(exe),str(old/'initial.f32'),str(n),str(steps),str(target)]
        stdout,stderr=out/(str(n)+'.stdout'),out/(str(n)+'.stderr');began=time.monotonic()
        with stdout.open('x') as o,stderr.open('x') as e:
            try:r=subprocess.run(command,stdout=o,stderr=e,timeout=120);status=r.returncode
            except subprocess.TimeoutExpired:status=124
        run={'n':n,'command':command,'exit_code':status,'wall_seconds':time.monotonic()-began,
             'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr)};runs.append(run)
        if status!=0:
            save(out/'failure.json',{'status':'failed','run':run,'benchmark_still_failed':True})
            raise RuntimeError('pressure trace failed')
        trace=json.loads((target/'trace.json').read_text());frames=trace['frames']
        assert frames[0]['step']==0 and frames[-1]['step']==steps
        assert all(a['step']<b['step'] for a,b in zip(frames,frames[1:]))
        final_match={key:sha(target/frames[-1][key])==old_row['output_sha256'][key+'.f64'] for key in ['velocity','density']}
        if not all(final_match.values()):
            save(out/'failure.json',{'status':'final_replay_mismatch','n':n,'final_match':final_match,'benchmark_still_failed':True})
            raise RuntimeError('frozen final fields changed during chunked replay')
        period=np.sqrt(1.5)*n*old_report['timestep_s']; cs2=(old_report['spacing_m']/old_report['timestep_s'])**2/3
        rows=[]
        for frame in frames:
            t=frame['time_s'];velocity=np.fromfile(target/frame['velocity'],dtype='<f8').reshape(n,n,n,3)
            density=np.fromfile(target/frame['density'],dtype='<f8').reshape(n,n,n)
            assert np.isfinite(velocity).all() and np.isfinite(density).all()
            actual=cs2*(density-density.mean());v_ref,p_ref=reference(n,t)
            norm=np.linalg.norm(p_ref);projection=float(np.sum(actual*p_ref)/np.sum(p_ref*p_ref))
            rows.append({'step':frame['step'],'time_s':t,'pressure_projection_multiplier':projection,
                'pressure_relative_l2':float(np.linalg.norm(actual-p_ref)/norm),
                'pressure_orthogonal_relative_l2':float(np.linalg.norm(actual-projection*p_ref)/norm),
                'velocity_relative_l2':float(np.linalg.norm(velocity-v_ref)/np.linalg.norm(v_ref))})
        original_error=failed['metrics'][name]['relative_pressure_l2']
        np.testing.assert_allclose(rows[-1]['pressure_relative_l2'],original_error,rtol=2e-12,atol=1e-14)
        t=np.array([r['time_s'] for r in rows]);y=np.array([r['pressure_projection_multiplier']-1 for r in rows])
        base=np.column_stack([np.ones(len(t)),t/.05]);full=np.column_stack([base,np.cos(2*np.pi*t/period),np.sin(2*np.pi*t/period)])
        base_residual=y-base@np.linalg.lstsq(base,y,rcond=None)[0]
        coefficients=np.linalg.lstsq(full,y,rcond=None)[0];full_residual=y-full@coefficients
        denominator=float(base_residual@base_residual)
        explained=float(1-(full_residual@full_residual)/denominator) if denominator>0 else None
        summaries.append({'n':n,'frames':len(rows),'acoustic_period_s':float(period),'final_replay_exact':final_match,
            'pressure_error_final':rows[-1]['pressure_relative_l2'],'projection_min':float(y.min()+1),
            'projection_max':float(y.max()+1),'predicted_frequency_fit_variance_explained':explained,
            'fit_coefficients':coefficients.tolist(),'fit_definition':'intercept + linear trend + sine/cosine at predicted period; exploratory, not a causal test'})
        all_rows.extend({'n':n,**row} for row in rows)
        print(json.dumps({'case':n,'frames':len(rows),'final_replay_exact':True,'fit_variance_explained':explained}),flush=True)
    assert all(sha(p)==h for p,h in sources.items()) and sha(exe)==binary_hash
    assert sha(FAILED/'results.json')==common['failed_benchmark_sha256']
    report={'schema':'hemo-beltrami-pressure-diagnostic-v1','diagnostic_completed':True,
            'failed_benchmark_still_failed':True,'exploratory_after_failure':True,
            'plan_sha256':PLAN_SHA,'contract_sha256':sha(out/'contract.json'),'source_sha256':sources,
            'binary_sha256':binary_hash,'runs':runs,'summaries':summaries,'frames':all_rows,
            'causal_mechanism_proven':False,'benchmark_gates_changed':False,'clinical_acceptance':False,
            'upload_or_publication':False,'wall_seconds':time.monotonic()-started,
            'output_bytes_before_report':sum(p.stat().st_size for p in out.rglob('*') if p.is_file()),
            'output_sha256':{str(p.relative_to(out)):sha(p) for p in sorted(out.rglob('*')) if p.is_file()}}
    save(out/'diagnostic.json',report)
    print(json.dumps({'completed':True,'cases':len(summaries),'wall_seconds':report['wall_seconds']}))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);p.add_argument('--binary',type=Path,required=True)
    args=p.parse_args();main(args.output,args.binary)
