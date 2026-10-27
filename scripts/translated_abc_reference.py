#!/usr/bin/env python3
"""Analytical translating unequal-amplitude Beltrami fields and identities."""
import math
import numpy as np
from periodic_velocity_pressure import recover

H=.004;RHO=1060.;MU=.004;NU=MU/RHO;T=.04
DRIFT=np.array([.003,-.002,.001]);A,B,C=.003,.004,.005


def field(n,t):
    index=(np.arange(n)+.5)*2*math.pi/n;k=2*math.pi/H
    z,y,x=np.meshgrid(index-DRIFT[2]*k*t,index-DRIFT[1]*k*t,index-DRIFT[0]*k*t,indexing='ij')
    decay=math.exp(-NU*k*k*t)
    b=decay*np.stack((A*np.sin(z)+C*np.cos(y),B*np.sin(x)+A*np.cos(z),C*np.sin(y)+B*np.cos(x)),axis=-1)
    velocity=b+DRIFT
    energy=np.sum(b*b,axis=-1);pressure=-.5*RHO*(energy-energy.mean())
    return velocity,pressure,b,(x,y,z)


def identities(n,t):
    u,p,b,(x,y,z)=field(n,t);k=2*math.pi/H;d=math.exp(-NU*k*k*t)
    j=np.zeros((n,n,n,3,3))
    j[...,0,1]=-C*k*d*np.sin(y);j[...,0,2]=A*k*d*np.cos(z)
    j[...,1,0]=B*k*d*np.cos(x);j[...,1,2]=-A*k*d*np.sin(z)
    j[...,2,0]=-B*k*d*np.sin(x);j[...,2,1]=C*k*d*np.cos(y)
    div=np.trace(j,axis1=-2,axis2=-1)
    curl=np.stack([j[...,2,1]-j[...,1,2],j[...,0,2]-j[...,2,0],j[...,1,0]-j[...,0,1]],axis=-1)
    derivative=-np.einsum('...ij,j->...i',j,DRIFT)-NU*k*k*b
    convection=np.einsum('...ij,...j->...i',j,u)
    pressure_gradient_over_density=-np.einsum('...ji,...j->...i',j,b)
    viscous=-NU*k*k*b
    momentum=derivative+convection+pressure_gradient_over_density-viscous
    recon=recover(u,H,RHO)
    return {'n':n,'time_s':t,'maximum_divergence_s_inv':float(np.max(abs(div))),
        'maximum_curl_mismatch_s_inv':float(np.max(abs(curl-k*b))),
        'maximum_momentum_residual_m_s2':float(np.max(abs(momentum))),
        'analytical_pressure_reconstruction_relative_error':float(np.linalg.norm(recon['pressure']-p)/np.linalg.norm(p)),
        'projection_change':recon['relative_velocity_change'],'poisson_residual':recon['pressure_residual'],
        'projected_divergence':recon['divergence_normalized']}
