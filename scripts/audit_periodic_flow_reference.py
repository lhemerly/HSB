#!/usr/bin/env python3
"""Independent conservative-form, classical RK4 periodic flow audit."""
import json, sys, time
from pathlib import Path
import numpy as np

N=12; L=.004; RHO=1060.; NU=.004/RHO; T=.032; A=.02

def operators(n):
    q=2*np.pi*np.fft.fftfreq(n,d=L/n)
    kz,ky,kx=np.meshgrid(q,q,q,indexing='ij')
    k=np.array([kx,ky,kz]); k2=(k*k).sum(axis=0)
    ix=np.fft.fftfreq(n)*n
    iz,iy,ix=np.meshgrid(ix,ix,ix,indexing='ij')
    mask=(3*np.abs(ix)<n)&(3*np.abs(iy)<n)&(3*np.abs(iz)<n)
    return k,k2,mask

def project(u,k,k2,mask):
    d=(u*k).sum(axis=0)
    result=u.copy(); nonzero=k2>0
    for i in range(3):result[i,nonzero]-=k[i,nonzero]*d[nonzero]/k2[nonzero]
    result[:,~mask]=0
    return result

def rhs(u,k,k2,mask):
    # Direct divergence of the six symmetric momentum fluxes, not u cross curl u.
    physical=np.fft.ifftn(u,axes=(1,2,3)).real
    d=np.zeros_like(u)
    for i in range(3):
        for j in range(i,3):
            p=np.fft.fftn(physical[i]*physical[j]); d[i]+=1j*k[j]*p
            if i!=j:d[j]+=1j*k[i]*p
    return -project(d,k,k2,mask)-NU*k2[None,...]*u

def advance(initial,steps,k,k2,mask):
    u=np.fft.fftn(initial,axes=(1,2,3));dt=T/steps
    for _ in range(steps):
        a=rhs(u,k,k2,mask);b=rhs(u+dt*a/2,k,k2,mask)
        c=rhs(u+dt*b/2,k,k2,mask);d=rhs(u+dt*c,k,k2,mask)
        u=u+dt*(a+2*b+2*c+d)/6
    return np.fft.ifftn(u,axes=(1,2,3)).real

def pressure(u,k,k2,mask):
    s=np.zeros(k2.shape,dtype=complex)
    for i in range(3):
        for j in range(3):s+=k[i]*k[j]*np.fft.fftn(u[i]*u[j])
    result=np.zeros_like(s);nz=(k2>0)&mask;result[nz]=-RHO*s[nz]/k2[nz]
    return np.fft.ifftn(result).real

def initial_tg(n):
    q=2*np.pi*(np.arange(n)+.5)/n;z,y,x=np.meshgrid(q,q,q,indexing='ij')
    return np.array([A*np.sin(x)*np.cos(y)*np.cos(z),-A*np.cos(x)*np.sin(y)*np.cos(z),np.zeros_like(x)])

def load(path,n):
    v=np.fromfile(path/'velocity.f64','<f8').reshape(n,n,n,3).transpose(3,0,1,2)
    p=np.fromfile(path/'pressure.f64','<f8').reshape(n,n,n)
    ini=np.fromfile(path/'initial.f64','<f8').reshape(n,n,n,3).transpose(3,0,1,2)
    report=json.loads((path/'report.json').read_text())
    assert np.isfinite(v).all() and np.isfinite(p).all() and report['steps']>0
    return ini,v,p,report

def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);start=time.monotonic()
    k,k2,mask=operators(N);initial=initial_tg(N)
    a=advance(initial,256,k,k2,mask);b=advance(initial,512,k,k2,mask)
    norm=np.linalg.norm(initial); convergence=np.linalg.norm(a-b)/norm
    p_ref=pressure(b,k,k2,mask); pnorm=np.linalg.norm(p_ref)
    cases={};errors=[]; checks={'reference_convergence':bool(convergence<1e-10)}
    for steps in (16,32,64):
        ini,v,p,r=load(root/f'tg-{steps}',N)
        err=np.linalg.norm(v-b)/norm; perr=np.linalg.norm(p-p_ref)/pnorm
        momentum=np.max(np.abs(v.mean(axis=(1,2,3))-ini.mean(axis=(1,2,3))))
        energy_ratio=np.sum(v*v)/np.sum(ini*ini)
        initial_error=np.linalg.norm(ini-initial)/norm
        ok=momentum<1e-12 and r['spectral_divergence']<1e-10 and energy_ratio<1 and initial_error<1e-14
        checks[f'tg_{steps}_invariants']=bool(ok);errors.append(err)
        cases[str(steps)]={'velocity_error':float(err),'pressure_error':float(perr),'mean_momentum_difference_m_s':float(momentum),'final_initial_energy_ratio':float(energy_ratio),'initial_error':float(initial_error),'normalized_divergence':r['spectral_divergence']}
    ratios=[errors[0]/errors[1],errors[1]/errors[2]]
    checks['temporal_refinement']=bool(min(ratios)>8)
    checks['fine_velocity']=bool(errors[-1]<1e-8)
    checks['fine_pressure']=bool(cases['64']['pressure_error']<1e-8)
    shear={}
    for n,steps in [(12,32),(24,64)]:
        ini,v,p,r=load(root/f'shear-{n}',n)
        expected=ini*np.exp(-NU*(2*np.pi/L)**2*T)
        err=np.linalg.norm(v-expected)/np.linalg.norm(expected);pmax=np.max(np.abs(p))
        checks[f'shear_{n}']=bool(err<1e-9 and pmax<1e-10)
        shear[str(n)]={'velocity_error':float(err),'maximum_pressure_pa':float(pmax)}
    report={'schema':'periodic-flow-independent-audit-v1','checks':checks,'status':'passed' if all(checks.values()) else 'failed','reference_difference':float(convergence),'velocity_refinement_ratios':[float(x) for x in ratios],'taylor_green':cases,'shear':shear,'elapsed_seconds':time.monotonic()-start,'limitations':'Periodic synthetic incompressible CPU reference only. Does not reproduce or fix the original lattice benchmark, general boundaries, coupling, GPU or clinical validity.'}
    with out.open('x') as f:json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(report),flush=True)
    return 0 if all(checks.values()) else 1
if __name__=='__main__':raise SystemExit(main())
