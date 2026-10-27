#!/usr/bin/env python3
"""Evaluate frozen convergence checks of the periodic spectral reference."""
import argparse
import hashlib
import json
import resource
import time
from pathlib import Path

import numpy as np
import mixed_flow_spectral_reference as ref


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def sample_centers(values,target):
    """Fourier-resample to new cell centers; drop the ambiguous target Nyquist."""
    n=values.shape[0]
    if values.shape[:3]!=(n,n,n) or target>n or target%2:raise ValueError('unsupported grid')
    coeff=np.fft.fftn(values,axes=(0,1,2))/(n**3)
    wave=np.rint(np.fft.fftfreq(target)*target).astype(int)
    z,y,x=np.meshgrid(wave,wave,wave,indexing='ij')
    indices=(z % n,y % n,x % n)
    phase=np.exp(2j*np.pi*(z+y+x)*(.5/target-.5/n))
    keep=(np.abs(x)<target/2)&(np.abs(y)<target/2)&(np.abs(z)<target/2)
    if values.ndim==4:
        spectrum=coeff[indices]*phase[...,None]*keep[...,None]*(target**3)
    else:
        spectrum=coeff[indices]*phase*keep*(target**3)
    out=np.fft.ifftn(spectrum,axes=(0,1,2))
    return out.real,float(np.max(np.abs(out.imag)))


def main(root,out):
    start=time.monotonic();keys=[('taylor',24,40),('beltrami',24,40),('mixed',48,20),('mixed',48,40),('mixed',48,80),('mixed',72,40)]
    reports={};sampled={};issues=[];resample_checks={}
    for kind,n,steps in keys:
        name=f'{kind}-{n}-{steps}';folder=root/name
        report=json.loads((folder/'report.json').read_text());reports[name]=report
        if (report['kind'],report['n'],report['steps'])!=(kind,n,steps):issues.append('identity '+name)
        for filename,digest in report['output_sha256'].items():
            if sha(folder/filename)!=digest:issues.append('output hash '+name+'/'+filename)
        m=report['metrics']
        if not m['finite'] or m['initial_divergence']>1e-10 or m['final_divergence']>1e-10 or abs(m['mean_pressure_pa'])>1e-12:issues.append('field checks '+name)
        if report['elapsed_s']>120 or report['peak_rss_kib']>2*1024*1024:issues.append('resources '+name)
        if kind!='mixed':
            if m['velocity_relative_l2']>1e-5 or m['pressure_relative_l2']>1e-5:issues.append('analytic checks '+name)
        else:
            sampled[name]={}
            for field,shape in [('velocity',(n,n,n,3)),('pressure',(n,n,n))]:
                array=np.fromfile(folder/(field+'.f64'),dtype='<f8').reshape(shape)
                sampled[name][field],imag=sample_centers(array,24)
                resample_checks[name+'-'+field]=imag
                if imag>1e-10:issues.append('resampling imaginary residual '+name+' '+field)
    known,imag=sample_centers(ref.initial(48,'mixed'),24)
    phase_error=float(np.max(np.abs(known-ref.initial(24,'mixed'))))
    if phase_error>1e-12 or imag>1e-12:issues.append('cell-center interpolation preflight')
    # Exercise frequencies that floating-point-to-integer truncation misindexes.
    for target,mode in ((24,7),(48,14)):
        q=(np.arange(72)+.5)*2*np.pi/72
        z,y,x=np.meshgrid(q,q,q,indexing='ij')
        wave=np.cos(mode*x+2*y-z)
        actual,imag=sample_centers(wave,target)
        t=(np.arange(target)+.5)*2*np.pi/target
        zz,yy,xx=np.meshgrid(t,t,t,indexing='ij')
        err=float(np.max(np.abs(actual-np.cos(mode*xx+2*yy-zz))))
        resample_checks[f'mode-{target}-{mode}']=err
        if err>1e-12 or imag>1e-12:issues.append(f'high-mode interpolation {target}')
    differences={}
    for field in ('velocity','pressure'):
        denom=np.linalg.norm(sampled['mixed-48-80'][field])
        a,b,c,d=[sampled[x][field] for x in ('mixed-48-20','mixed-48-40','mixed-48-80','mixed-72-40')]
        low=float(np.linalg.norm(a-b)/denom);high=float(np.linalg.norm(b-c)/denom);space=float(np.linalg.norm(b-d)/denom)
        bound=.001 if field=='velocity' else .005
        checks={'time_decreases':high<low,'time_fine':high<=bound,'space':space<=bound}
        if not all(checks.values()):issues.append(field+' convergence')
        differences[field]={'20_to_40':low,'40_to_80':high,'48_to_72_at_40':space,'checks':checks}
    elapsed=time.monotonic()-start
    # All workers are separate sequential processes; sum their elapsed time and the audit.
    total=sum(r['elapsed_s'] for r in reports.values())+elapsed
    if total>1800:issues.append('campaign time')
    result={'schema':'mixed-flow-reference-audit-v1','passed':not issues,'issues':issues,
        'source_sha256':{'plan':sha(Path('docs/mixed-flow-reference-plan.md')),'solver':sha(Path(ref.__file__)),'audit':sha(Path(__file__))},
        'report_sha256':{name:sha(root/name/'report.json') for name in reports},'reports':reports,
        'differences':differences,'resampling_imaginary_max':max(resample_checks.values()),'known_field_resampling_max_abs':phase_error,
        'campaign_run_seconds':total,'audit_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'original_beltrami_failed':True,'clinical_acceptance':False}
    out.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'issues':issues,'differences':differences,'phase_error':phase_error}),flush=True)
    return result['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    if a.output.exists():raise SystemExit('output already exists')
    raise SystemExit(0 if main(a.input,a.output) else 2)
