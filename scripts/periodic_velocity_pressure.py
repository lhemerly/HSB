#!/usr/bin/env python3
"""Diagnostic incompressible pressure from periodic collocated SI velocity.

Projects and de-aliases velocity; it does not recover compressible pressure or
supply pressure boundaries. Output pressure has zero spatial mean.
"""
import math
import numpy as np


def recover(velocity, length_m, density):
    u=np.asarray(velocity,dtype=np.float64)
    if u.ndim!=4 or u.shape[-1]!=3 or len(set(u.shape[:3]))!=1 or not 8<=u.shape[0]<=128:
        raise ValueError('expected a bounded cubic velocity field')
    if not np.isfinite(u).all() or not math.isfinite(length_m) or length_m<=0 or not math.isfinite(density) or density<=0:
        raise ValueError('nonfinite or invalid physical inputs')
    n=u.shape[0]
    integer=np.fft.fftfreq(n)*n
    k=integer*(2*np.pi/length_m)
    kz,ky,kx=np.meshgrid(k,k,k,indexing='ij')
    iz,iy,ix=np.meshgrid(integer,integer,integer,indexing='ij')
    mask=(np.abs(ix)<n/3)&(np.abs(iy)<n/3)&(np.abs(iz)<n/3)
    kv=np.stack([kx,ky,kz],axis=-1)
    k2=np.sum(kv*kv,axis=-1)
    inverse=np.zeros_like(k2);inverse[k2>0]=1/k2[k2>0]
    uh=np.fft.fftn(u,axes=(0,1,2))
    divh=np.sum(kv*uh,axis=-1)
    projected=(uh-kv*divh[...,None]*inverse[...,None])*mask[...,None]
    up_complex=np.fft.ifftn(projected,axes=(0,1,2))
    up=up_complex.real
    source=np.zeros((n,n,n),dtype=np.complex128)
    for i in range(3):
        for j in range(3):
            source+=kv[...,i]*kv[...,j]*np.fft.fftn(up[...,i]*up[...,j])
    source*=mask
    ph=-density*source*inverse
    pcomplex=np.fft.ifftn(ph)
    p=pcomplex.real;p-=np.mean(p)
    div=np.fft.ifftn(1j*np.sum(kv*projected,axis=-1)).real
    rhs=density*source
    residual=-k2*np.fft.fftn(p)-rhs
    denom=np.linalg.norm(rhs.ravel())
    poisson_error=float(np.linalg.norm(residual.ravel())/denom) if denom>0 else float(np.linalg.norm(residual.ravel()))
    vel_norm=np.linalg.norm(up.ravel())
    div_norm=length_m*np.linalg.norm(div.ravel())/vel_norm if vel_norm else float(np.linalg.norm(div.ravel()))
    original_norm=np.linalg.norm(u.ravel())
    change=np.linalg.norm((up-u).ravel())/original_norm if original_norm else float(np.linalg.norm(up.ravel()))
    return {'velocity':up,'pressure':p,'pressure_residual':poisson_error,
        'divergence_normalized':float(div_norm),'relative_velocity_change':float(change),
        'max_imaginary':max(float(np.max(np.abs(pcomplex.imag))),float(np.max(np.abs(up_complex.imag))))}
