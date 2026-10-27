#!/usr/bin/env python3
"""Predict archived mixed-flow initialization effects with a discrete operator."""
import argparse
import itertools
import json
import resource
import shutil
import time
from pathlib import Path

import numpy as np
import audit_mixed_flow_reference as sampling
import diagnose_beltrami_discrete_acoustics as lattice

ROOT=Path('data/direct-flow-validation/mixed-pressure-precision-v1')
AUDIT=Path('data/direct-flow-validation/mixed-pressure-precision-audit-v2.json')
PREVIOUS=Path('data/direct-flow-validation/mixed-lattice-v2')
PREVIOUS_AUDIT=Path('data/direct-flow-validation/mixed-lattice-audit-v2.json')
REF=Path('data/direct-flow-validation/mixed-reference-v1/mixed-72-40')
REF_AUDIT=Path('data/direct-flow-validation/mixed-reference-audit-v2.json')
PLAN=Path('docs/mixed-discrete-acoustic-plan.md')
N=24;STEPS=(164,328,656);H=.004;RHO=1060.;T=.04


def fft(v):return np.fft.fftn(v,axes=(0,1,2))/(N**3)


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    old=json.loads((ROOT/'results.json').read_text());oa=json.loads(AUDIT.read_text())
    prior=json.loads((PREVIOUS/'results.json').read_text());pa=json.loads(PREVIOUS_AUDIT.read_text())
    ra=json.loads(REF_AUDIT.read_text());rr=json.loads((REF/'report.json').read_text())
    if not (old['completed'] and old['checks_passed'] and oa['passed'] and oa['results_sha256']==lattice.sha(ROOT/'results.json')
        and prior['completed'] and not prior['variant_passed']['corrected'] and pa['passed'] and pa['results_sha256']==lattice.sha(PREVIOUS/'results.json')
        and ra['passed'] and ra['report_sha256']['mixed-72-40']==lattice.sha(REF/'report.json')):raise RuntimeError('archive audit mismatch')
    for filename,digest in rr['output_sha256'].items():
        if lattice.sha(REF/filename)!=digest:raise RuntimeError('reference hash')
    paths=[PLAN,Path('scripts/diagnose_mixed_discrete_acoustics.py'),Path('scripts/diagnose_beltrami_discrete_acoustics.py'),
           Path('scripts/audit_mixed_flow_reference.py'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    hashes={str(p):lattice.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    waves=np.array([w for w in itertools.product(range(-5,6),repeat=3) if w!=(0,0,0)],dtype=int)
    indices=(waves[:,2]%N,waves[:,1]%N,waves[:,0]%N)
    initial_files={};output_files={};cases=[];pressures={};predictions={};observations={}
    for s in STEPS:
        initial=[];densities=[];runrows=[]
        for variant in ('equilibrium','corrected'):
            seed=PREVIOUS/f'seed-24-{s}'/(variant+'.f32');expected=prior['seedrows'][f'24-{s}'][variant+'_sha256']
            if lattice.sha(seed)!=expected:raise RuntimeError('seed hash '+str(seed))
            initial_files[str(seed)]=expected;initial.append(np.fromfile(seed,dtype='<f4').reshape(N,N,N,19).astype('f8'))
            row=next(r for r in old['runs'] if r['name']==f'{variant}-{s}-full')
            if row['initial_sha256']!=expected or row['status']!='completed':raise RuntimeError('f64 run input')
            path=ROOT/row['name']/'density.f64';digest=lattice.sha(path)
            if digest!=row['output_sha256']['density.f64']:raise RuntimeError('f64 density hash')
            output_files[str(path)]=digest;densities.append(np.fromfile(path,dtype='<f8').reshape(N,N,N));runrows.append(row)
        if runrows[0]['report']['omega_f32_widened']!=runrows[1]['report']['omega_f32_widened']:raise RuntimeError('relaxation mismatch')
        omega=runrows[0]['report']['omega_f32_widened']
        delta=initial[1]-initial[0];state=fft(delta)[indices]
        equilibrium=lattice.W[:,None]*(1.+3.*(lattice.C@lattice.C.T))
        collision=(1.-omega)*np.eye(19)+omega*equilibrium
        operator=np.array([collision*np.exp(-2j*np.pi*(lattice.C@w)/N)[None,:] for w in waves])
        step_prediction=np.einsum('mij,mj->mi',operator,state)
        step_observation=fft(lattice.real_step(delta,omega))[indices]
        step_error=float(np.max(np.abs(step_prediction-step_observation)))
        prop=np.einsum('mij,mj->mi',np.linalg.matrix_power(operator,s),state)
        cs2=(H/N/(T/s))**2/3
        modes=cs2*RHO*np.sum(prop,axis=-1)
        spectrum=np.zeros((N,N,N),dtype='c16');spectrum[indices]=modes*(N**3)
        modeled_complex=np.fft.ifftn(spectrum);imag=float(np.max(np.abs(modeled_complex.imag)))
        model=modeled_complex.real;pressure=[cs2*(density-density.mean()) for density in densities]
        observed=pressure[1]-pressure[0];obsft=fft(observed);norm=float(np.linalg.norm(observed));rms=norm/np.sqrt(N**3)
        selected=float(np.sum(np.abs(obsft[indices])**2));total=float(np.sum(np.abs(obsft)**2))
        outside=max(0.,1-selected/total) if total>0 else None
        rel=float(np.linalg.norm(model-observed)/norm) if rms>1e-15 else None
        obs_file=out/f'observed-{s}.f64';pred_file=out/f'predicted-{s}.f64'
        observed.astype('<f8').tofile(obs_file);model.astype('<f8').tofile(pred_file)
        for p in (obs_file,pred_file):output_files[str(p)]=lattice.sha(p)
        cases.append({'steps':s,'omega':omega,'observed_rms_pa':rms,'outside_selected_energy_fraction':outside,
           'selected_modes_cover_95_percent':outside is not None and outside<=.05,'prediction_relative_error':rel,
           'diagnostic_agreement':rel is not None and rel<=.30,'one_step_max_error':step_error,'model_imaginary_max_pa':imag,
           'finite':bool(np.isfinite(model).all() and np.isfinite(observed).all()),
           'observed_sha256':lattice.sha(obs_file),'predicted_sha256':lattice.sha(pred_file)})
        pressures[s]=pressure;observations[s]=observed;predictions[s]=model
        print(json.dumps({'steps':s,'relative_error':rel,'outside':outside,'one_step':step_error}),flush=True)
    ref=np.fromfile(REF/'pressure.f64',dtype='<f8').reshape(72,72,72);pr,imag=sampling.sample_centers(ref,N)
    if imag>1e-10:raise RuntimeError('reference sampling')
    refnorm=np.linalg.norm(pr);changes=[]
    for a,b in zip(STEPS,STEPS[1:]):
        actual=pressures[b][1]-pressures[a][1]
        estimate=pressures[b][0]-pressures[a][0]+predictions[b]-predictions[a]
        norm=float(np.linalg.norm(actual));rms=norm/np.sqrt(N**3)
        rel=float(np.linalg.norm(estimate-actual)/norm) if rms>1e-15 else None
        changes.append({'steps':[a,b],'actual_relative_to_reference':float(norm/refnorm),
           'predicted_relative_to_reference':float(np.linalg.norm(estimate)/refnorm),
           'prediction_relative_error':rel,'diagnostic_agreement':rel is not None and rel<=.30})
    elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in out.rglob('*') if p.is_file())
    completed=len(cases)==3 and len(changes)==2
    checks=all(c['finite'] and c['one_step_max_error']<=1e-12 and c['model_imaginary_max_pa']<=1e-10 for c in cases)
    report={'schema':'mixed-discrete-acoustic-diagnostic-v1','completed':completed,'preflight_passed':checks,
      'all_case_agreement':all(c['diagnostic_agreement'] for c in cases),'all_change_agreement':all(c['diagnostic_agreement'] for c in changes),
      'observed_trend_increases':changes[1]['actual_relative_to_reference']>changes[0]['actual_relative_to_reference'],
      'predicted_trend_increases':changes[1]['predicted_relative_to_reference']>changes[0]['predicted_relative_to_reference'],
      'threshold':.30,'wavevector_extent':5,'wavevector_count':len(waves),'cases':cases,'changes':changes,
      'source_sha256':hashes,'archive_results_sha256':lattice.sha(ROOT/'results.json'),'archive_audit_sha256':lattice.sha(AUDIT),
      'previous_results_sha256':lattice.sha(PREVIOUS/'results.json'),'previous_audit_sha256':lattice.sha(PREVIOUS_AUDIT),
      'reference_audit_sha256':lattice.sha(REF_AUDIT),'archive_seed_sha256':initial_files,'file_sha256':output_files,
      'elapsed_s':elapsed,'peak_rss_kib':rss,'output_bytes_before_report':size,'resource_passed':elapsed<=120 and rss<=2*1024*1024 and size<=1024**3,
      'corrected_gate_still_failed':True,'original_beltrami_failed':True,'causation_proven':False,'clinical_acceptance':False}
    with (out/'results.json').open('x') as f:json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'completed':completed,'preflight_passed':checks,'case_agreement':report['all_case_agreement'],'change_agreement':report['all_change_agreement'],'changes':changes}),flush=True)
    return completed and checks and report['resource_passed']


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
