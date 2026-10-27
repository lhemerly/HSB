#!/usr/bin/env python3
"""Explicit 12³ discrete Fourier cross-check for periodic mixed fields."""
from functools import lru_cache
import math
import numpy as np


@lru_cache(maxsize=1)
def basis():
    n=12;size=n**3;coords=np.indices((n,n,n)).reshape(3,-1).T
    frequencies=np.fft.fftfreq(n)*n
    fz,fy,fx=np.meshgrid(frequencies,frequencies,frequencies,indexing='ij')
    modes=np.stack([fz.ravel(),fy.ravel(),fx.ravel()],axis=1)
    k=np.stack([fx.ravel(),fy.ravel(),fz.ravel()],axis=1)*(2*math.pi/.004)
    transform=np.exp(-2j*math.pi*(modes@coords.T)/n)
    mask=np.all(np.abs(modes)<n/3,axis=1)
    return transform,k,mask,size


def direct12(velocity):
    u=np.asarray(velocity,dtype=np.float64)
    if u.shape!=(12,12,12,3) or not np.isfinite(u).all():raise ValueError('invalid direct 12 grid')
    transform,k,mask,size=basis();uh=transform@u.reshape(size,3)
    for mode in range(size):
        if not mask[mode]:uh[mode]=0.;continue
        k2=float(np.dot(k[mode],k[mode]))
        if k2>0:uh[mode]-=k[mode]*(np.dot(k[mode],uh[mode])/k2)
    projected=(transform.conj().T@uh/size).real
    pressure_modes=np.zeros(size,dtype=np.complex128)
    for i in range(3):
        for j in range(3):
            pressure_modes+=k[:,i]*k[:,j]*(transform@(projected[:,i]*projected[:,j]))
    for mode in range(size):
        k2=float(np.dot(k[mode],k[mode]))
        pressure_modes[mode]=-1060.*pressure_modes[mode]/k2 if mask[mode] and k2>0 else 0.
    pressure=(transform.conj().T@pressure_modes/size).real
    pressure-=pressure.mean()
    return projected.reshape(12,12,12,3),pressure.reshape(12,12,12)
