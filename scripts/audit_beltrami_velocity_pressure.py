#!/usr/bin/env python3
"""Independently recompute saved periodic pressure diagnostics and direct DFT."""
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from direct_periodic_velocity_pressure import direct

ROOT=Path('data/direct-flow-validation/beltrami-v3')
OUT=Path('data/direct-flow-validation/beltrami-velocity-pressure-v1')
REPORT=Path('docs/evidence/beltrami-velocity-pressure.json')
AUDIT=Path('docs/evidence/beltrami-velocity-pressure-audit.json')
FROZEN=Path('docs/evidence/direct-flow-beltrami-results.json')


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def analytic(n):
    t=.05; length=.004;rho=1060.;amp=.005*math.exp(-(.004/rho)*(2*math.pi/length)**2*t)
    zz,yy,xx=np.indices((n,n,n));scale=2*math.pi/n
    z=(zz+.5)*scale;y=(yy+.5)*scale;x=(xx+.5)*scale
    u=amp*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
    p=-rho*.5*np.sum(u*u,axis=-1);p-=p.mean()
    return u,p


def independent_field(u,pressure):
    n=u.shape[0];m=np.fft.fftfreq(n)*n;w=m*(2*math.pi/.004)
    kz,ky,kx=np.meshgrid(w,w,w,indexing='ij');ks=[kx,ky,kz]
    mz,my,mx=np.meshgrid(m,m,m,indexing='ij')
    mask=(abs(mx)<n/3)&(abs(my)<n/3)&(abs(mz)<n/3)
    uhat=[np.fft.fftn(u[...,i]) for i in range(3)]
    divergence=1j*sum(ks[i]*uhat[i] for i in range(3))
    divnorm=.004*np.linalg.norm(np.fft.ifftn(divergence).real)/np.linalg.norm(u)
    source=sum(ks[i]*ks[j]*np.fft.fftn(u[...,i]*u[...,j]) for i in range(3) for j in range(3))*mask
    rhs=1060.*source;k2=sum(k*k for k in ks)
    residual=-k2*np.fft.fftn(pressure)-rhs
    norm=np.linalg.norm(rhs)
    return float(np.linalg.norm(residual)/norm if norm else np.linalg.norm(residual)),float(divnorm)


def main():
    report=json.loads(REPORT.read_text());frozen=json.loads(FROZEN.read_text())
    if not report['passed'] or not all(report['formulation_checks'].values()) or not report['original_benchmark_still_failed'] or frozen['passed_all_declared_gates']:
        raise ValueError('frozen status or formulation gate mismatch')
    if report['frozen_benchmark_sha256']!=sha(FROZEN) or not all(sha(p)==h for p,h in report['source_sha256'].items()):
        raise ValueError('source or benchmark digest mismatch')
    rows={r['name']:r for r in frozen['runs']};errors={'eos':0.,'poisson':0.,'divergence':0.,'pressure_residual':0.,'direct_8_velocity':0.,'direct_8_pressure':0.,'velocity_error':0.,'comparison':0.}
    arrays={}
    for row in report['runs']:
        name=row['name'];original=rows[name];n=row['n'];path=ROOT/name
        if row['input_velocity_sha256']!=sha(path/'velocity.f64') or row['input_density_sha256']!=sha(path/'density.f64'):
            raise ValueError('archived raw field changed')
        if any(sha(path/f)!=original['output_sha256'][f] for f in ('velocity.f64','density.f64','report.json')):
            raise ValueError('archive differs from frozen campaign')
        velocity=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        density=np.fromfile(path/'density.f64',dtype='<f8').reshape(n,n,n)
        pp=OUT/(name+'-pressure.npy');vp=OUT/(name+'-velocity.npy')
        if sha(pp)!=row['pressure_sha256'] or sha(vp)!=row['velocity_sha256']:
            raise ValueError('diagnostic output hash mismatch')
        pressure=np.load(pp,allow_pickle=False);projected=np.load(vp,allow_pickle=False)
        ref_u,ref_p=analytic(n);ref_p_norm=np.linalg.norm(ref_p);ref_u_norm=np.linalg.norm(ref_u)
        meta=original['report'];eos=(meta['spacing_m']/meta['timestep_s'])**2/3*(density-density.mean())
        p_err=float(np.linalg.norm(pressure-ref_p)/ref_p_norm);e_err=float(np.linalg.norm(eos-ref_p)/ref_p_norm)
        v_err=float(np.linalg.norm(projected-ref_u)/ref_u_norm)
        errors['poisson']=max(errors['poisson'],abs(p_err-row['poisson_pressure_error']))
        errors['eos']=max(errors['eos'],abs(e_err-row['eos_pressure_error']),abs(e_err-frozen['metrics'][name]['relative_pressure_l2']))
        errors['velocity_error']=max(errors['velocity_error'],abs(v_err-row['velocity_error_after_projection']))
        residual,divergence=independent_field(projected,pressure)
        errors['pressure_residual']=max(errors['pressure_residual'],residual)
        errors['divergence']=max(errors['divergence'],divergence)
        if n==8:
            du,dp=direct(velocity,.004,1060.)
            errors['direct_8_velocity']=max(errors['direct_8_velocity'],float(np.linalg.norm(du-projected)/ref_u_norm))
            errors['direct_8_pressure']=max(errors['direct_8_pressure'],float(np.linalg.norm(dp-pressure)/ref_p_norm))
        arrays[name]={'eos':eos,'pressure':pressure,'ref':ref_p}
    for n,steps in ((8,23),(16,91),(32,363)):
        a=arrays[f'beltrami-{n}-{steps}-cpu'];b=arrays[f'beltrami-{n}-{steps}-vulkan'];den=np.linalg.norm(a['ref'])
        for k in ('eos','pressure'):
            value=float(np.linalg.norm(a[k]-b[k])/den)
            errors['comparison']=max(errors['comparison'],abs(value-report['comparisons'][f'{n}-cpu-vulkan'][k]))
    for backend in ('cpu','vulkan'):
        names=[f'beltrami-16-{s}-{backend}' for s in (91,182,364)];den=np.linalg.norm(arrays[names[0]]['ref'])
        for k in ('eos','pressure'):
            for idx,(a,b) in enumerate(zip(names,names[1:])):
                value=float(np.linalg.norm(arrays[a][k]-arrays[b][k])/den)
                errors['comparison']=max(errors['comparison'],abs(value-report['comparisons'][f'{backend}-time_sensitivity'][k][idx]))
    checks={'run_count':len(report['runs'])==10,'reported_errors':max(errors['eos'],errors['poisson'],errors['velocity_error'],errors['comparison'])<=1e-10,
        'independent_pressure_residual':errors['pressure_residual']<=1e-10,'projected_divergence':errors['divergence']<=1e-10,
        'direct_dft_both_n8':max(errors['direct_8_velocity'],errors['direct_8_pressure'])<=1e-10}
    out={'schema':'hemo-beltrami-velocity-pressure-audit-v1','passed':all(checks.values()),'checks':checks,'errors':errors,
        'diagnostic_sha256':sha(REPORT),'audit_source_sha256':sha(__file__),'frozen_result_sha256':sha(FROZEN),
        'scope':'independent arithmetic and direct DFT; original failed gate is unchanged'}
    AUDIT.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(out,indent=2));return 0 if out['passed'] else 1


if __name__=='__main__':raise SystemExit(main())
