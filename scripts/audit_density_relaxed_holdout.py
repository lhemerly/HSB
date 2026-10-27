#!/usr/bin/env python3
"""Audit saved density-relaxed holdout seeds, reference and metrics."""
import argparse
import hashlib
import json
import math
import resource
import time
from pathlib import Path

import numpy as np
import audit_density_relaxed_init as solver_audit
import audit_mixed_flow_lattice as direct_dft
import audit_mixed_flow_reference as sampling

REF=Path('data/direct-flow-validation/density-holdout-reference-v1')
CASES=((12,41),(24,164),(48,653),(24,328),(24,656))
H=.004;T=.04;RHO=1060.;A=.0045


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def field(n):
    q=(np.arange(n)+.5)*2*math.pi/n;z,y,x=np.meshgrid(q,q,q,indexing='ij')
    return A*np.stack((np.sin(z)+.25*np.cos(2*y),.75*np.sin(x)+.2*np.cos(2*z),.4*np.sin(y)+.3*np.cos(2*x)),axis=-1)


def pressure(u,n):
    k=2*math.pi*np.fft.fftfreq(n,d=H/n);kz,ky,kx=np.meshgrid(k,k,k,indexing='ij');ks=(kx,ky,kz);k2=kx*kx+ky*ky+kz*kz
    jac=np.empty((n,n,n,3,3))
    for i in range(3):
        v=np.fft.fftn(u[...,i])
        for j in range(3):jac[...,i,j]=np.fft.ifftn(1j*ks[j]*v).real
    source=-RHO*np.einsum('...ij,...ji->...',jac,jac);spec=np.fft.fftn(source);phat=np.zeros_like(spec)
    np.divide(-spec,k2,out=phat,where=k2!=0)
    return np.fft.ifftn(phat).real


def audit(root):
    start=time.monotonic();report=json.loads((root/'results.json').read_text());contract=json.loads((root/'contract.json').read_text());ref=json.loads((REF/'results.json').read_text());issues=[];rows=[];metrics={};arrays={};live_source_mismatches=[]
    if not report['completed'] or sha(root/'contract.json')!=report['contract_sha256']:issues.append('campaign or contract')
    if not ref['passed'] or sha(REF/'results.json')!=contract['reference_results_sha256']:issues.append('reference')
    for p,h in report['source_sha256'].items():
        if sha(root/'sources'/p)!=h:issues.append('source snapshot '+p)
        if not Path(p).is_file() or sha(Path(p))!=h:live_source_mismatches.append(p)
    for kind,h in contract['binary_sha256'].items():
        if sha(root/(kind+'-executable'))!=h:issues.append('binary '+kind)
    reference_arrays={}
    for p,h in ref['source_sha256'].items():
        if sha(REF/'sources'/p)!=h or sha(Path(p))!=h:issues.append('reference source '+p)
    for run in ref['runs']:
        n=run['report']['n'];s=run['report']['steps'];folder=REF/f'ref-{n}-{s}'
        for name,h in run['report']['output_sha256'].items():
            if sha(folder/name)!=h:issues.append('reference output')
        reference_arrays[(n,s)]={}
        for name,shape in [('velocity',(n,n,n,3)),('pressure',(n,n,n))]:
            value=np.fromfile(folder/(name+'.f64'),dtype='<f8').reshape(shape)
            sampled,imag=sampling.sample_centers(value,24)
            if not np.isfinite(value).all() or imag>1e-10:issues.append('reference finite or sampling')
            reference_arrays[(n,s)][name]=sampled
    ref_checks={}
    for component in ('velocity','pressure'):
        coarse=reference_arrays[(48,40)][component];fine=reference_arrays[(48,80)][component];spatial=reference_arrays[(72,40)][component]
        denom=np.linalg.norm(fine);temporal=float(np.linalg.norm(coarse-fine)/denom);grid=float(np.linalg.norm(coarse-spatial)/denom)
        bounds=.001 if component=='velocity' else .005
        if temporal>bounds or grid>bounds or abs(temporal-ref['differences'][component]['40_to_80'])>1e-12 or abs(grid-ref['differences'][component]['48_to_72_at_40'])>1e-12:issues.append('reference refinement '+component)
        ref_checks[component]={'time_difference':temporal,'grid_difference':grid}
    rawv=np.fromfile(REF/'ref-72-40/velocity.f64',dtype='<f8').reshape(72,72,72,3)
    rawp=np.fromfile(REF/'ref-72-40/pressure.f64',dtype='<f8').reshape(72,72,72);refs={};dft_error=0.
    for n in (12,24,48):
        rv,_=sampling.sample_centers(rawv,n);rp,_=sampling.sample_centers(rawp,n);refs[n]=(rv,rp)
        idx=(n//3,n//4,n//2)
        dft_error=max(dft_error,float(np.max(np.abs(direct_dft.direct_dft(rawv,n,idx)-rv[idx]))),float(abs(direct_dft.direct_dft(rawp,n,idx)-rp[idx])))
    if dft_error>1e-11:issues.append('reference interpolation')
    solver_audit.T=T
    for n,s in CASES:
        label=f'{n}-{s}';info=report['seeds'][label];field_path=root/f'fields-{label}.f64';f=np.fromfile(field_path,dtype='<f8').reshape(n,n,n,7)
        if sha(field_path)!=info['fields_sha256']:issues.append('fields hash '+label)
        u=field(n);cs2=(H/n/(T/s))**2/3;r=1+pressure(u,n)/(RHO*cs2)
        field_error=max(float(np.max(np.abs(f[...,0]-r))),float(np.max(np.abs(f[...,1:4]-u))),float(np.max(np.abs(f[...,4:7]))))
        if field_error>1e-12:issues.append('initial field '+label)
        for key,name in [('standard',f'standard-{label}'),('one',f'relaxed-{label}-one'),('full',f'relaxed-{label}-full')]:
            job=info['standard'] if key=='standard' else info['jobs'][key];folder=root/name
            if job['exit_code']!=0 or not job['resource_passed']:issues.append('job '+name)
            for file,h in job['output_sha256'].items():
                if sha(folder/file)!=h:issues.append('seed output '+name+'/'+file)
        original=root/f'standard-{label}/equilibrium.f32';candidate=root/f'relaxed-{label}-full/initial.f32'
        if sha(original)!=info['original_sha256'] or sha(candidate)!=info['candidate_sha256']:issues.append('seed hash '+label)
        base=np.fromfile(original,dtype='<f4').reshape(n,n,n,19).astype('f8')
        final=np.fromfile(root/f'relaxed-{label}-full/final.f64',dtype='<f8').reshape(n,n,n,19)
        half=np.fromfile(root/f'relaxed-{label}-full/halfway.f64',dtype='<f8').reshape(n,n,n,19)
        saved=np.fromfile(candidate,dtype='<f4').reshape(n,n,n,19)
        one=np.fromfile(root/f'relaxed-{label}-one/final.f64',dtype='<f8').reshape(n,n,n,19)
        oneerr=float(np.max(np.abs(one-solver_audit.one_step(base,base,n,s))))
        residual=float(np.linalg.norm(solver_audit.one_step(final,base,n,s)-final)/np.linalg.norm(final-base))
        ratio=float(np.linalg.norm(final-half)/np.linalg.norm(final-base));rho0,j0=solver_audit.moments(base);rho,j=solver_audit.moments(final);rr,jj=solver_audit.moments(saved.astype('f8'));u0=j0/rho0[...,None]
        velocity_before=float(np.max(np.abs(j/rho[...,None]-u0)));velocity_after=float(np.max(np.abs(jj/rr[...,None]-u0)));mass=float(abs(np.mean(rho)/np.mean(rho0)-1.))
        if oneerr>1e-12 or ratio>.005 or velocity_before>1e-12 or velocity_after>2e-7 or mass>1e-12 or not np.array_equal(final.astype('<f4'),saved):issues.append('seed preflight '+label)
        if abs(ratio-info['jobs']['full']['report']['relative_half_to_full'])>1e-12:issues.append('iteration ratio '+label)
        vr,pr=refs[n]
        for variant in ('equilibrium','relaxed'):
            seed_hash=sha(original if variant=='equilibrium' else candidate)
            for backend in ('f64','cpu','vulkan'):
                key=f'{variant}-{n}-{s}-{backend}';run=next(x for x in report['runs'] if x['variant']==variant and x['name']==f'mixed-{n}-{s}-{backend}');folder=root/variant/run['name']
                if run['status']!='completed' or not run['resource_passed'] or run['initial_sha256']!=seed_hash:issues.append('run '+key)
                for name,h in run['output_sha256'].items():
                    if sha(folder/name)!=h:issues.append('output '+key+'/'+name)
                density=np.fromfile(folder/'density.f64',dtype='<f8').reshape(n,n,n);v=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
                p=(H/n/(T/s))**2/3*(density-density.mean());ve=float(np.linalg.norm(v-vr)/np.linalg.norm(vr));pe=float(np.linalg.norm(p-pr)/np.linalg.norm(pr))
                saved_metric=report['metrics'][key]
                if abs(ve-saved_metric['velocity_error'])>1e-12 or abs(pe-saved_metric['pressure_error'])>1e-12:issues.append('metric '+key)
                metrics[key]=(ve,pe);arrays[key]=(v,p)
        rows.append({'n':n,'steps':s,'field_max_error':field_error,'one_step_max_error':oneerr,'fixed_point_residual_relative':residual,
                     'half_to_full_relative':ratio,'velocity_before':velocity_before,'velocity_after':velocity_after,'mean_mass_relative':mass})
        print(json.dumps(rows[-1]),flush=True)
    checks={}
    for variant in ('equilibrium','relaxed'):
        for backend in ('f64','cpu','vulkan'):
            key=f'{variant}-{backend}';p=[metrics[f'{variant}-{n}-{s}-{backend}'][1] for n,s in CASES[:3]]
            pressure_gate=p[0]>p[1]>p[2];vr,pr=refs[24];timed=[arrays[f'{variant}-24-{s}-{backend}'] for s in (164,328,656)]
            dp=[float(np.linalg.norm(timed[i][1]-timed[i+1][1])/np.linalg.norm(pr)) for i in (0,1)];pressure_time=dp[1]<=.05 and dp[1]<=dp[0]
            if pressure_gate!=report['gates'][key]['pressure_refinement'] or pressure_time!=report['gates'][key]['pressure_sensitivity']:issues.append('pressure gates '+key)
            if variant=='relaxed':
                improvement=p[-1]<=metrics[f'equilibrium-48-653-{backend}'][1]
                if improvement!=report['gates'][key]['fine_pressure_no_worse_than_control']:issues.append('improvement gate '+key)
            checks[key]={'pressure_errors':p,'pressure_refinement':pressure_gate,'pressure_time_differences':dp,'pressure_sensitivity':pressure_time}
    elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {'schema':'density-relaxed-holdout-audit-v1','passed':not issues and len(rows)==5 and elapsed<=120 and rss<=2*1024*1024,
       'issues':issues,'results_sha256':sha(root/'results.json'),'audit_script_sha256':sha(Path(__file__)),'cases':rows,'pressure_checks':checks,'reference_checks':ref_checks,
       'direct_dft_max_abs':dft_error,'elapsed_s':elapsed,'peak_rss_kib':rss,'live_source_mismatches':live_source_mismatches,
       'original_beltrami_still_failed':True,'clinical_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    result=audit(a.input)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues'],'pressure_checks':result['pressure_checks']}),flush=True)
    raise SystemExit(0 if result['passed'] else 2)
