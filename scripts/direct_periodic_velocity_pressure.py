#!/usr/bin/env python3
"""Slow explicit DFT cross-check for the N=8 periodic diagnostic."""
import math
import numpy as np


def direct(velocity,length,density):
    v=np.asarray(velocity,dtype=np.float64)
    if v.shape!=(8,8,8,3) or not np.isfinite(v).all() or length<=0 or density<=0:
        raise ValueError('direct cross-check requires finite N=8 input')
    n=8;size=n**3
    coords=np.indices((n,n,n)).reshape(3,-1).T
    frequencies=np.fft.fftfreq(n)*n
    fz,fy,fx=np.meshgrid(frequencies,frequencies,frequencies,indexing='ij')
    ks=np.stack((fx.ravel(),fy.ravel(),fz.ravel()),axis=1)*(2*math.pi/length)
    phase_modes=np.stack((fz.ravel(),fy.ravel(),fx.ravel()),axis=1)
    transform=np.exp(-2j*math.pi*(phase_modes@coords.T)/n)
    uh=transform@v.reshape(size,3)
    mask=np.all(np.abs(phase_modes)<n/3,axis=1)
    for m in range(size):
        if not mask[m]: uh[m]=0.;continue
        norm=float(np.dot(ks[m],ks[m]))
        if norm>0: uh[m]-=ks[m]*(np.dot(ks[m],uh[m])/norm)
    projected=(transform.conj().T@uh/size).real
    ph=np.zeros(size,dtype=np.complex128)
    for i in range(3):
        for j in range(3):
            ph+=ks[:,i]*ks[:,j]*(transform@(projected[:,i]*projected[:,j]))
    for m in range(size):
        norm=float(np.dot(ks[m],ks[m]))
        ph[m]=-density*ph[m]/norm if mask[m] and norm>0 else 0.
    pressure=(transform.conj().T@ph/size).real
    pressure-=pressure.mean()
    return projected.reshape(n,n,n,3),pressure.reshape(n,n,n)
