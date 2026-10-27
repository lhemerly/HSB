#!/usr/bin/env python3
"""Bounded independent periodic incompressible spectral reference."""
import argparse
import hashlib
import json
import math
import resource
import time
from pathlib import Path

import numpy as np

L=.004;RHO=1060.;NU=.004/RHO;A=.005;T=.04


def sha(path):
    with open(path,'rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


class Spectral:
    def __init__(self,n):
        self.n=n
        freq=np.fft.fftfreq(n)*n
        z,y,x=np.meshgrid(freq,freq,freq,indexing='ij')
        self.k=(2*np.pi/L)*np.stack((x,y,z),axis=-1)
        self.k2=np.sum(self.k*self.k,axis=-1)
        self.mask=(np.abs(x)<n/3)&(np.abs(y)<n/3)&(np.abs(z)<n/3)

    def fft(self,v):
        return np.fft.fftn(v,axes=(0,1,2))

    def ifft(self,v):
        return np.fft.ifftn(v,axes=(0,1,2)).real

    def project(self,v):
        dot=np.sum(self.k*v,axis=-1)
        factor=np.zeros_like(dot)
        np.divide(dot,self.k2,out=factor,where=self.k2!=0)
        return (v-self.k*factor[...,None])*self.mask[...,None]

    def nonlinear(self,uhat):
        u=self.ifft(uhat)
        omega=self.ifft(1j*np.cross(self.k,uhat))
        crosshat=self.fft(np.cross(u,omega))
        return self.project(crosshat)

    def pressure(self,uhat):
        u=self.ifft(uhat)
        omega=self.ifft(1j*np.cross(self.k,uhat))
        crosshat=self.fft(np.cross(u,omega))
        divhat=1j*np.sum(self.k*crosshat,axis=-1)
        qhat=np.zeros_like(divhat)
        np.divide(-divhat,self.k2,out=qhat,where=self.k2!=0)
        phat=RHO*(qhat-self.fft(np.sum(u*u,axis=-1)/2))*self.mask
        phat[0,0,0]=0
        return self.ifft(phat)

    def advance(self,uhat,steps):
        dt=T/steps
        half=np.exp(-NU*self.k2*dt/2)[...,None]
        full=half*half
        for _ in range(steps):
            n0=self.nonlinear(uhat)
            n1=self.nonlinear(half*(uhat+dt*n0/2))
            n2=self.nonlinear(half*uhat+dt*n1/2)
            n3=self.nonlinear(full*uhat+dt*half*n2)
            uhat=full*uhat+(dt/6)*(full*n0+2*half*n1+2*half*n2+n3)
        return uhat

    def divergence(self,uhat):
        return float(np.linalg.norm(self.ifft(1j*np.sum(self.k*uhat,axis=-1)))/math.sqrt(self.n**3)/(A*2*np.pi/L))


def initial(n,kind):
    q=(np.arange(n)+.5)*2*np.pi/n
    z,y,x=np.meshgrid(q,q,q,indexing='ij')
    if kind=='mixed':
        return A*np.stack((np.sin(z)+.3*np.cos(2*y),.7*np.sin(x)+.2*np.cos(z),.4*np.sin(y)+.1*np.cos(2*x)),axis=-1)
    if kind=='taylor':
        return A*np.stack((np.sin(x)*np.cos(y),-np.cos(x)*np.sin(y),np.zeros_like(x)),axis=-1)
    if kind=='beltrami':
        return A*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
    raise ValueError(kind)


def analytical(n,kind):
    q=(np.arange(n)+.5)*2*np.pi/n
    z,y,x=np.meshgrid(q,q,q,indexing='ij')
    k=2*np.pi/L
    if kind=='taylor':
        decay=math.exp(-2*NU*k*k*T)
        return initial(n,kind)*decay,RHO*A*A/4*decay**2*(np.cos(2*x)+np.cos(2*y))
    if kind=='beltrami':
        decay=math.exp(-NU*k*k*T)
        u=initial(n,kind)*decay
        return u,-RHO/2*(np.sum(u*u,axis=-1)-3*A*A*decay**2)
    raise ValueError(kind)


def run(kind,n,steps,out):
    out.mkdir(parents=True,exist_ok=False)
    start=time.monotonic();grid=Spectral(n);uhat=grid.project(grid.fft(initial(n,kind)))
    initial_div=grid.divergence(uhat)
    final=grid.advance(uhat,steps)
    velocity=grid.ifft(final);pressure=grid.pressure(final)
    velocity.astype('<f8').tofile(out/'velocity.f64');pressure.astype('<f8').tofile(out/'pressure.f64')
    metrics={'initial_divergence':initial_div,'final_divergence':grid.divergence(final),
        'mean_pressure_pa':float(np.mean(pressure)),
        'finite':bool(np.isfinite(velocity).all() and np.isfinite(pressure).all())}
    if kind!='mixed':
        vr,pr=analytical(n,kind)
        metrics['velocity_relative_l2']=float(np.linalg.norm(velocity-vr)/np.linalg.norm(vr))
        metrics['pressure_relative_l2']=float(np.linalg.norm(pressure-pr)/np.linalg.norm(pr))
    report={'kind':kind,'n':n,'steps':steps,'duration_s':T,'box_length_m':L,'density_kg_m3':RHO,
        'kinematic_viscosity_m2_s':NU,'amplitude_m_s':A,'metrics':metrics,
        'output_sha256':{'velocity.f64':sha(out/'velocity.f64'),'pressure.f64':sha(out/'pressure.f64')},
        'elapsed_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (out/'report.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'kind':kind,'n':n,'steps':steps,'metrics':metrics,'elapsed_s':report['elapsed_s']}),flush=True)


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--kind',choices=('mixed','taylor','beltrami'),required=True)
    p.add_argument('--n',type=int,required=True);p.add_argument('--steps',type=int,required=True)
    p.add_argument('--output',type=Path,required=True)
    args=p.parse_args()
    if (args.kind,args.n,args.steps) not in [('taylor',24,40),('beltrami',24,40),('mixed',48,20),('mixed',48,40),('mixed',48,80),('mixed',72,40)]:
        raise SystemExit('unsupported reference case')
    run(args.kind,args.n,args.steps,args.output)
