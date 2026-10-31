#!/usr/bin/env python3
"""Independent volume quadrature on frozen Oseen MINI results."""
import json,sys
from pathlib import Path
import numpy as np

def quadrature(order):
    x,w=np.polynomial.legendre.leggauss(order);x=(x+1)/2;w=w/2
    a,b,c=np.meshgrid(x,x,x,indexing='ij');wa,wb,wc=np.meshgrid(w,w,w,indexing='ij')
    lam=np.stack(((1-a)*(1-b)*(1-c),a,(1-a)*b,(1-a)*(1-b)*c),axis=-1).reshape(-1,4)
    return lam,(wa*wb*wc*(1-a)**2*(1-b)).reshape(-1)*6

def calc(d,order):
    lam,w=quadrature(order);p=np.array(d['vertices']);cells=np.array(d['cells']);u=np.array(d['velocity']);bubble=np.array(d['bubble_velocity']);pressure=np.array(d['pressure']);pi=np.pi
    total=np.zeros(6)
    for ci,ids in enumerate(cells):
        xyz=p[ids];geom=np.column_stack((np.ones(4),xyz));vol=abs(np.linalg.det(geom))/6;g=np.linalg.inv(geom)[1:,:].T;pos=lam@xyz
        nodal=lam@u[ids];shape=256*np.prod(lam,axis=1);full=nodal+shape[:,None]*bubble[ci];x,y,z=pos.T
        ref=.11*np.column_stack((np.sin(pi*x)*np.cos(pi*y)*np.sin(pi*z),-np.cos(pi*x)*np.sin(pi*y)*np.sin(pi*z),np.zeros(len(x))))
        pcalc=lam@pressure[ids];pexact=.4*x-.2*y+.1*z
        gradbubble=256*(np.prod(lam,axis=1)[:,None]/lam)@g;div=np.sum(u[ids]*g)+gradbubble@bubble[ci]
        quantities=[np.sum((full-ref)**2,axis=1),np.sum(ref**2,axis=1),np.sum((nodal-ref)**2,axis=1),(pcalc-pexact)**2,pexact**2,div**2]
        total+=vol*np.array([np.dot(w,q) for q in quantities])
    return {'velocity_volume_relative':float(np.sqrt(total[0]/total[1])),'velocity_nodal_only_volume_relative':float(np.sqrt(total[2]/total[1])),'pressure_volume_relative':float(np.sqrt(total[3]/total[4])),'divergence_l2_per_s':float(np.sqrt(total[5]))}

def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);prior=json.loads((root/'audit.json').read_text());assert prior['scientific_status']=='failed';cases=[];qualified=True
    for n in (2,3,4):
        d=json.loads((root/f'case-{n}.json').read_text());assert d['schema']=='tetra-oseen-manufactured-v1';lo=calc(d,8);hi=calc(d,12);diff=max(abs(lo[k]-hi[k]) for k in lo);qualified &= diff<=1e-8;cases.append({'n':n,'order8':lo,'order12':hi,'maximum_order_difference':diff,'original_nodal':next(c for c in prior['cases'] if c['n']==n)})
    result={'schema':'tetra-oseen-volume-diagnostic-v1','status':'qualified' if qualified else 'failed','prior_scientific_status':'failed','cases':cases,'limitations':'Post-hoc quadrature on one observed synthetic Oseen step; not an accuracy gate, independent spatial discretization, or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True);return 0 if qualified else 1
if __name__=='__main__':raise SystemExit(main())
