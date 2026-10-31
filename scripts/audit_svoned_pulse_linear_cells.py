#!/usr/bin/env python3
"""Separate scalar hyperbolic cell-integral audit of the linear tube reference."""
import cmath
import hashlib
import json
import math
import sys
from pathlib import Path

A=1e-4;K=4e5/3;RHO=1060.;MU=.004;L=.1;RP=RD=5e6;C=1e-8;QPEAK=5e-7;RAMP=.05
DRAG=8*math.pi*MU/(RHO*A);SIZES=(100,200,400);TIMES=tuple(.005*i for i in range(1,21));N=4096;M=2048;ABSCISSA=22.


def scalar_integral(s,n,index):
    z=RHO/A*(s+DRAG);y=2*A*s/K;g=cmath.sqrt(z*y);zc=cmath.sqrt(z/y);zl=RP+RD/(1+s*RD*C)
    ql=1/(cmath.cosh(g*L)+(zl/zc)*cmath.sinh(g*L));dx=L/n;x0=dx*index;x1=dx*(index+1)
    u0=g*(L-x0);u1=g*(L-x1);sh=(cmath.sinh(u0)-cmath.sinh(u1))/(g*dx);ch=(cmath.cosh(u0)-cmath.cosh(u1))/(g*dx)
    source=(QPEAK/RAMP)*(1-2*cmath.exp(-RAMP*s)+cmath.exp(-2*RAMP*s))/(s*s)
    return ql*(zl*sh+zc*ch)*source,ql*(sh+(zl/zc)*ch)*source


def weights():
    w=[0.]*(M+1);mid=M//2;w[mid]=1.
    for j in range(mid,0,-1):w[j-1]=w[j]*j/(M-j+1)
    for j in range(mid,M):w[j+1]=w[j]*(M-j)/(j+1)
    total=math.fsum(w);w=[x/total for x in w]
    if abs(math.fsum(w)-1.)>1e-14 or min(w)<0:raise ValueError('invalid Euler weights')
    return w


WEIGHTS=weights()
def invert(t,n,index):
    p,q=scalar_integral(ABSCISSA/(2*t),n,index);sp=.5*p.real;sq=.5*q.real;ps=[sp];qs=[sq]
    for i in range(1,N+M+1):
        p,q=scalar_integral(complex(ABSCISSA,2*math.pi*i)/(2*t),n,index);sign=-1 if i%2 else 1
        sp+=sign*p.real;sq+=sign*q.real;ps.append(sp);qs.append(sq)
    scale=math.exp(ABSCISSA/2)/t
    return scale*math.fsum(WEIGHTS[j]*ps[N+j] for j in range(M+1)),scale*math.fsum(WEIGHTS[j]*qs[N+j] for j in range(M+1))


def main(reference,out):
    d=json.loads(reference.read_text())
    if d.get('status')!='qualified' or not all(d['checks'].values()) or d.get('sizes')!=list(SIZES) or d.get('times_s')!=list(TIMES) or d.get('settings',{}).get('deepest')!=[22.,4096,2048]:raise ValueError('full reference qualification or metadata mismatch')
    rows=d['rows']['deepest'];total=sum(SIZES)
    if len(rows)!=20 or any(len(row)!=2*total or not all(math.isfinite(v) for v in row) for row in rows):raise ValueError('invalid reference profile')
    errors=[];offset=0
    for n in SIZES:
        for i in (0,n//4,n//2,3*n//4,n-1):
            for j,t in enumerate(TIMES):
                p,q=invert(t,n,i);errors.append({'cells':n,'cell':i,'time_s':t,'pressure_error_pa':abs(p-rows[j][offset+i]),'flow_error_m3_s':abs(q-rows[j][total+offset+i])})
        offset+=n
    maxp=max(e['pressure_error_pa'] for e in errors);maxq=max(e['flow_error_m3_s'] for e in errors);checks={'pressure':maxp<.002,'flow':maxq<2e-11,'count':len(errors)==300}
    report={'status':'qualified' if all(checks.values()) else 'failed','checks':checks,'reference_sha256':hashlib.sha256(reference.read_bytes()).hexdigest(),'pressure_max_pa':maxp,'flow_max_m3_s':maxq,'cases':errors,'method':'scalar hyperbolic integration between cell edges and separate Euler summation'}
    with out.open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:report[k] for k in ('status','checks','pressure_max_pa','flow_max_m3_s')},sort_keys=True))
    if report['status']!='qualified':raise SystemExit('independent full-reference audit failed; comparison withheld')

if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: audit_svoned_pulse_linear_cells.py QUALIFIED_REFERENCE NEW_REPORT')
    main(Path(sys.argv[1]),Path(sys.argv[2]))
