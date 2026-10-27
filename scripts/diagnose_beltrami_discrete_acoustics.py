#!/usr/bin/env python3
"""Parameter-free discrete acoustic prediction for an archived perturbation."""
import argparse,hashlib,itertools,json,math,resource,shutil,time
from pathlib import Path
import numpy as np

H=.004;RHO=1060.;NU=.004/1060.;A=.005
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]],dtype=np.int64)
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype=np.float32).astype(np.float64)
ROOT=Path('data/direct-flow-validation/initialization-experiment-v2')
AUDIT=Path('data/direct-flow-validation/initialization-experiment-audit-v2.json')
DIAGNOSTIC=Path('data/direct-flow-validation/pressure-diagnostic-v2/diagnostic.json')

def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def modes():
    out=[]
    for zero in range(3):
        for x,y in itertools.product((-1,1),repeat=2):
            v=[];others=iter((x,y))
            for j in range(3):v.append(0 if j==zero else next(others))
            out.append(tuple(v))
    return sorted(out)
def fft(array):return np.fft.fftn(array,axes=(0,1,2))/np.prod(array.shape[:3])
def selected(array,wavenumbers,n):
    return np.array([array[kz%n,ky%n,kx%n] for kx,ky,kz in wavenumbers])
def pressure_initial(n):
    axis=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(axis,axis,axis,indexing='ij')
    u=A*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
    speed=np.sum(u*u,axis=-1);return -.5*RHO*(speed-speed.mean())
def real_step(delta,omega):
    stream=np.empty_like(delta)
    for q,(cx,cy,cz) in enumerate(C):stream[...,q]=np.roll(delta[...,q],(int(cz),int(cy),int(cx)),axis=(0,1,2))
    rho=stream.sum(axis=-1);momentum=np.einsum('...q,qj->...j',stream,C)
    eq=W*(rho[...,None]+3*np.einsum('...j,qj->...q',momentum,C))
    return (1-omega)*stream+omega*eq
def main(out):
    out.mkdir(parents=True,exist_ok=False);started=time.monotonic()
    summary_path=ROOT/'summary.json';summary=json.loads(summary_path.read_text());audit=json.loads(AUDIT.read_text());prior=json.loads(DIAGNOSTIC.read_text())
    if not summary['complete'] or summary['original_benchmark_passed'] or not audit['passed'] or audit['summary_sha256']!=sha(summary_path):raise RuntimeError('archived initialization audit failed')
    if not prior['diagnostic_completed'] or not prior['failed_benchmark_still_failed']:raise RuntimeError('failed benchmark evidence missing')
    source=Path(__file__).resolve().relative_to(Path.cwd().resolve());paths=[source,Path('docs/beltrami-discrete-acoustic-plan.md'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    source_hashes={str(p):sha(p) for p in paths}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    wave=modes();results=[];all_files={};all_checks=[]
    for n,total in [(8,23),(16,91),(32,363)]:
        if time.monotonic()-started>1800:raise RuntimeError('campaign time limit')
        control=ROOT/f'control-{n}';corrected=ROOT/f'continuity-{n}'
        traces=[json.loads((p/'trace'/'trace.json').read_text()) for p in (control,corrected)]
        schedules=[[f['step'] for f in t['frames']] for t in traces]
        if schedules[0]!=schedules[1] or schedules[0][0]!=0 or schedules[0][-1]!=total:raise RuntimeError('unmatched trace schedule')
        for p in (control,corrected):
            for rel in ['initial.f32','trace/trace.json']+[f'trace/{f["density"]}' for f in traces[0]['frames']]:
                full=p/rel;key=str(full.relative_to(ROOT));digest=sha(full)
                if summary['output_sha256'].get(key)!=digest:raise RuntimeError('archived file hash mismatch '+key)
                all_files[str(full)]=digest
        initial=[np.fromfile(p/'initial.f32',dtype='<f4').reshape(n,n,n,19).astype('f8') for p in (control,corrected)]
        delta=initial[1]-initial[0];df=fft(delta);state=selected(df,wave,n)
        matched=[r for r in summary['runs'] if r['n']==n and r['variant']=='continuity']
        if len(matched)!=1:raise RuntimeError('missing case metadata')
        omega=float(np.float32(1./matched[0]['tau']))
        equilibrium=W[:,None]*(1.+3.*(C@C.T));collision=(1.-omega)*np.eye(19)+omega*equilibrium
        operators=np.array([collision*np.exp(-2j*np.pi*(C@np.array(k))/n)[None,:] for k in wave])
        next_modes=np.einsum('mij,mj->mi',operators,state);actual_step=selected(fft(real_step(delta,omega)),wave,n)
        one_step_error=float(np.max(np.abs(next_modes-actual_step)))
        pref=pressure_initial(n);pref_fft=fft(pref);pref_modes=selected(pref_fft,wave,n)
        support=pref_fft.copy()
        for kx,ky,kz in wave:support[kz%n,ky%n,kx%n]=0
        support_error=float(np.linalg.norm(support)/np.linalg.norm(pref_fft))
        conjugate_error=float(max(abs(pref_fft[kz%n,ky%n,kx%n]-np.conj(pref_fft[-kz%n,-ky%n,-kx%n])) for kx,ky,kz in wave))
        if one_step_error>1e-12 or support_error>1e-12 or conjugate_error>1e-12:raise RuntimeError('discrete preflight failed')
        h=H/n;dt=.05/total;cs2=(h/dt)**2/3;frames=[];numerical=[];predicted=[];current=0
        for frame_a,frame_b in zip(*[t['frames'] for t in traces]):
            step=frame_a['step'];t=frame_a['time_s']
            if step!=frame_b['step'] or t!=frame_b['time_s']:raise RuntimeError('unmatched timestamps')
            while current<step:
                state=np.einsum('mij,mj->mi',operators,state);current+=1
            density_a=np.fromfile(control/'trace'/frame_a['density'],dtype='<f8').reshape(n,n,n)
            density_b=np.fromfile(corrected/'trace'/frame_b['density'],dtype='<f8').reshape(n,n,n)
            obs=cs2*selected(fft(density_b-density_a),wave,n);estimate=cs2*RHO*state.sum(axis=1)
            reference=pref_modes*math.exp(-2*NU*(2*math.pi/H)**2*t)
            projection=np.vdot(reference,obs)/np.vdot(reference,reference)
            projection_model=np.vdot(reference,estimate)/np.vdot(reference,reference)
            orthogonal=float(np.linalg.norm(obs-projection*reference)/np.linalg.norm(reference))
            numerical.append(obs);predicted.append(estimate)
            frames.append({'step':step,'time_s':t,'observed_modes_pa':[[float(v.real),float(v.imag)] for v in obs],
                'predicted_modes_pa':[[float(v.real),float(v.imag)] for v in estimate],
                'observed_pressure_projection':float(projection.real),'observed_projection_imaginary':float(projection.imag),
                'predicted_pressure_projection':float(projection_model.real),'orthogonal_to_reference_relative':orthogonal})
        actual=np.array(numerical);model=np.array(predicted);denom=float(np.linalg.norm(actual[1:]));err=float(np.linalg.norm(model[1:]-actual[1:]))
        rel=err/denom if denom>1e-15 else None
        per_mode=[]
        for i,k in enumerate(wave):
            d=float(np.linalg.norm(actual[1:,i]));per_mode.append({'wavevector_xyz':k,'relative_error':float(np.linalg.norm(model[1:,i]-actual[1:,i])/d) if d>1e-15 else None})
        check={'one_step_error_lattice':one_step_error,'analytical_support_ratio':support_error,'conjugate_error_pa':conjugate_error,
            'finite':bool(np.isfinite(actual).all() and np.isfinite(model).all()),'observed_norm_pa':denom,'absolute_error_norm_pa':err,
            'relative_error':rel,'diagnostic_agreement':rel is not None and rel<=.30,'initial_mode_error_pa':float(np.max(np.abs(actual[0]-model[0]))),
            'per_mode':per_mode,'frames':frames,'omega_f32_widened':omega,'n':n,'steps':total}
        results.append(check);all_checks.append(check['finite'] and check['diagnostic_agreement'])
        print(json.dumps({'n':n,'relative_error':rel,'agreement':check['diagnostic_agreement'],'one_step_error':one_step_error}),flush=True)
    maxrss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;elapsed=time.monotonic()-started
    size=sum(p.stat().st_size for p in out.rglob('*') if p.is_file())
    report={'schema':'beltrami-discrete-acoustics-v1','completed':len(results)==3,'all_diagnostic_agreement':all(all_checks),
        'threshold':.30,'cases':results,'wavevectors_xyz':wave,'archive_summary_sha256':sha(summary_path),'archive_audit_sha256':sha(AUDIT),
        'archive_pressure_diagnostic_sha256':sha(DIAGNOSTIC),'archived_input_sha256':all_files,'source_sha256':source_hashes,
        'elapsed_s':elapsed,'peak_rss_kib':maxrss,'output_bytes_before_report':size,
        'resource_passed':elapsed<=120 and maxrss<=2*1024*1024 and size<=1024**3,
        'original_benchmark_still_failed':True,'causation_proven':False,'independent_acceptance':False,'clinical_acceptance':False}
    with (out/'results.json').open('x') as f:json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    return report['completed'] and report['resource_passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
