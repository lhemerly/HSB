#!/usr/bin/env python3
"""Reconstruct mixed-flow seeds and comparison metrics from saved arrays."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import audit_mixed_flow_reference as sampling

L=.004;RHO=1060.;T=.04
CASES=((12,41),(24,164),(48,653),(24,328),(24,656))
C=np.array([(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),
 (1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),
 (0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)])
W=np.asarray([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def direct_dft(values,target,index):
    n=values.shape[0];f=np.fft.fftn(values,axes=(0,1,2))/(n**3)
    wave=np.rint(np.fft.fftfreq(n)*n).astype(int);z,y,x=np.meshgrid(wave,wave,wave,indexing='ij')
    keep=(np.abs(z)<target/2)&(np.abs(y)<target/2)&(np.abs(x)<target/2)
    iz,iy,ix=index
    angle=2*np.pi*(z*((iz+.5)/target-.5/n)+y*((iy+.5)/target-.5/n)+x*((ix+.5)/target-.5/n))
    phase=np.exp(1j*angle)*keep
    return np.sum(f*phase[...,None],axis=(0,1,2)) if values.ndim==4 else np.sum(f*phase)


def audit(root,reference,audit_path):
    result=json.loads((root/'results.json').read_text());contract=json.loads((root/'contract.json').read_text());issues=[];rows=[];arrays={}
    if not result['completed'] or sha(root/'contract.json')!=result['contract_sha256']:issues.append('campaign/contract')
    if sha(audit_path)!=contract['reference_audit_sha256']:issues.append('reference audit hash')
    reference_audit=json.loads(audit_path.read_text())
    if not reference_audit['passed']:issues.append('reference not accepted')
    for p,h in result['source_sha256'].items():
        if sha(root/'sources'/p)!=h:issues.append('source snapshot '+p)
    for k,h in contract['binary_sha256'].items():
        if sha(root/(k+'-executable'))!=h:issues.append('binary '+k)
    refdir=reference/'mixed-72-40';refreport=json.loads((refdir/'report.json').read_text())
    if sha(refdir/'report.json')!=reference_audit['report_sha256']['mixed-72-40']:issues.append('reference report')
    for name,h in refreport['output_sha256'].items():
        if sha(refdir/name)!=h:issues.append('reference output '+name)
    rv=np.fromfile(refdir/'velocity.f64',dtype='<f8').reshape(72,72,72,3)
    rp=np.fromfile(refdir/'pressure.f64',dtype='<f8').reshape(72,72,72)
    refs={};max_dft=0.
    for n in (12,24,48):
        v,_=sampling.sample_centers(rv,n);p,_=sampling.sample_centers(rp,n);refs[n]=(v,p)
        for idx in ((0,0,0),(n//3,n//4,n//2)):
            max_dft=max(max_dft,float(np.max(np.abs(direct_dft(rv,n,idx)-v[idx]))),float(abs(direct_dft(rp,n,idx)-p[idx])))
    if max_dft>1e-11:issues.append('direct DFT interpolation')
    for n,steps in CASES:
        seedrow=result['seedrows'][f'{n}-{steps}'];field_path=root/f'fields-{n}-{steps}.f64'
        if sha(field_path)!=seedrow['fields_sha256']:issues.append('input fields hash')
        f=np.fromfile(field_path,dtype='<f8').reshape(n,n,n,7);seed=root/f'seed-{n}-{steps}'
        ctrl=np.fromfile(seed/'equilibrium.f32',dtype='<f4').reshape(n,n,n,19)
        corrected=np.fromfile(seed/'corrected.f32',dtype='<f4').reshape(n,n,n,19)
        for variant in ('equilibrium','corrected'):
            if sha(seed/(variant+'.f32'))!=seedrow[variant+'_sha256']:issues.append('seed hash')
        expected=(ctrl.astype('f8')+3*W*f[...,0,None]*(T/steps)/(L/n)*np.einsum('qa,...a->...q',C,f[...,4:7])).astype('<f4')
        initial_difference=float(np.max(np.abs(expected.astype('f8')-corrected.astype('f8'))))
        if initial_difference>6e-8:issues.append('corrected seed')
        vr,pr=refs[n]
        for variant in ('equilibrium','corrected'):
            for backend in ('cpu','vulkan'):
                key=f'{variant}-{n}-{steps}-{backend}'
                run=next(r for r in result['runs'] if r['variant']==variant and r['name']==f'mixed-{n}-{steps}-{backend}')
                directory=root/variant/run['name']
                if run['initial_sha256']!=sha(seed/(variant+'.f32')) or run['status']!='completed' or not run['resource_passed']:issues.append('run '+key)
                for filename,h in run['output_sha256'].items():
                    if sha(directory/filename)!=h:issues.append('output hash '+key+'/'+filename)
                v=np.fromfile(directory/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
                density=np.fromfile(directory/'density.f64',dtype='<f8').reshape(n,n,n)
                populations=np.fromfile(directory/'trial.f64',dtype='<f8')
                p=(L/n/(T/steps))**2/3*(density-density.mean())
                ve=float(np.linalg.norm(v-vr)/np.linalg.norm(vr));pe=float(np.linalg.norm(p-pr)/np.linalg.norm(pr))
                expected_metrics=result['metrics'][key]
                if abs(ve-expected_metrics['velocity_error'])>1e-12 or abs(pe-expected_metrics['pressure_error'])>1e-12:issues.append('metric '+key)
                if not (np.isfinite(v).all() and np.isfinite(density).all() and np.min(density)>0 and np.isfinite(populations).all() and np.min(populations)>0):issues.append('finite/positive '+key)
                arrays[key]=(v,p)
                rows.append({'key':key,'velocity_error':ve,'pressure_error':pe,'max_initial_reconstruction_error':initial_difference})
    gate_checks={}
    for variant in ('equilibrium','corrected'):
        for backend in ('cpu','vulkan'):
            a=[arrays[f'{variant}-24-{s}-{backend}'] for s in (164,328,656)];vr,pr=refs[24]
            dv=[float(np.linalg.norm(a[i][0]-a[i+1][0])/np.linalg.norm(vr)) for i in (0,1)]
            dp=[float(np.linalg.norm(a[i][1]-a[i+1][1])/np.linalg.norm(pr)) for i in (0,1)]
            k=f'{variant}-{backend}';vpass=dv[1]<=.02 and dv[1]<=dv[0];ppass=dp[1]<=.05 and dp[1]<=dp[0]
            if vpass!=result['gates'][k]['velocity_time_sensitivity'] or ppass!=result['gates'][k]['pressure_time_sensitivity']:issues.append('time gate '+k)
            gate_checks[k]={'velocity_time_differences':dv,'pressure_time_differences':dp,'velocity_pass':vpass,'pressure_pass':ppass}
    return {'schema':'mixed-flow-lattice-audit-v1','passed':not issues and len(rows)==20,'issues':issues,
       'results_sha256':sha(root/'results.json'),'audit_script_sha256':sha(Path(__file__)),'cases':rows,
       'time_gates':gate_checks,'direct_dft_max_abs':max_dft,'original_beltrami_failed':True,'clinical_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    result=audit(a.input,Path('data/direct-flow-validation/mixed-reference-v1'),Path('data/direct-flow-validation/mixed-reference-audit-v2.json'))
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues'],'time_gates':result['time_gates'],'direct_dft_max_abs':result['direct_dft_max_abs']}),flush=True)
    raise SystemExit(0 if result['passed'] else 2)
