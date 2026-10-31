#!/usr/bin/env python3
"""Freeze a linear modal channel/reservoir reference before compact runs."""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
import reference_pressure_reservoir as rk4

CASES=((8,91),(16,363),(32,1450),(16,726),(16,1452))
H=.004;RHO=1060.;NU=.004/RHO;COMPLIANCE=5e-7;END=.2
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def modal(n,steps,modes):
    length=(n-1)*H/n; p0=100.*length
    m=np.arange(1,2*modes,2,dtype=np.float64)
    decay=NU*(m*np.pi/H)**2
    gain=4./(m*np.pi*RHO*length)
    flow=2.*H*H/(m*np.pi)
    velocity_scale=gain[0]*p0/decay[0]
    a=np.zeros((modes+1,modes+1),dtype=np.float64)
    a[np.arange(modes),np.arange(modes)]=-decay
    a[:-1,-1]=gain*p0/velocity_scale
    a[-1,:-1]=-2.*flow*velocity_scale/(COMPLIANCE*p0)
    eigenvectors,transform=None,None
    eigenvalues,eigenvectors=np.linalg.eig(a)
    initial=np.zeros(modes+1);initial[-1]=1.
    transform=np.linalg.solve(eigenvectors,initial)
    if not np.all(np.isfinite(eigenvalues)) or not np.all(np.isfinite(transform)):raise ValueError('reference eigenvalues')
    dt=END/steps
    def state(t):
        v=eigenvectors @ (np.exp(eigenvalues*t)*transform)
        if np.max(np.abs(v.imag))>1e-9:raise ValueError('reference imaginary residual')
        return float(p0*v[-1].real),float(flow @ (velocity_scale*v[:-1].real))
    out=[]
    for k in (1,2,3,4):
        step=math.floor(steps*k/4+.5); p,_=state(step*dt);_,q=state((step-.5)*dt)
        out.append({'step':step,'time_s':step*dt,'midpoint_s':(step-.5)*dt,'pressure_difference_pa':p,'midpoint_flow_m3_s':q})
    return out

def main():
    if len(sys.argv)!=2:raise ValueError('usage: reference_sparse_reservoir.py NEW_OUTPUT')
    output=Path(sys.argv[1]);rows=[]
    for n,steps in CASES:
        low=modal(n,steps,32);fine=modal(n,steps,64);independent=rk4.evolve(n,steps,64,32000)
        pscale=100.*(n-1)*H/n;qscale=max(abs(x['midpoint_flow_m3_s']) for x in fine)
        if not math.isfinite(qscale) or qscale<=0:raise ValueError('reference flow norm')
        errors={}
        for label,other in [('modes',low),('rk4',independent)]:
            errors[label]={'pressure':max(abs(a['pressure_difference_pa']-b['pressure_difference_pa'])/pscale for a,b in zip(fine,other)),
                           'flow':max(abs(a['midpoint_flow_m3_s']-b['midpoint_flow_m3_s'])/qscale for a,b in zip(fine,other))}
        passed=all(x['pressure']<=.001 and x['flow']<=.001 for x in errors.values())
        rows.append({'n':n,'steps':steps,'initial_pressure_difference_pa':pscale,'reference_flow_scale_m3_s':qscale,'phases':fine,'checks':errors,'passed':passed})
        print(f'reference {n}/{steps} convergence {passed}',flush=True)
    result={'schema':'sparse-reservoir-modal-reference-v1','passed':all(r['passed'] for r in rows),'cases':rows,'numpy_version':np.__version__,
            'reference_script_sha256':sha(Path(__file__)),'rk4_script_sha256':sha(Path(rk4.__file__)),'clinical_validation':False}
    with output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    if not result['passed']:raise SystemExit(1)
if __name__=='__main__':main()
