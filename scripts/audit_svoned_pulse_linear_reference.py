#!/usr/bin/env python3
"""Independent scalar transmission-matrix audit of the linear tube reference."""
import cmath
import hashlib
import json
import math
import sys
from pathlib import Path

A=1e-4;K=4e5/3;RHO=1060.;MU=.004;L=.1;RP=RD=5e6;C=1e-8;QPEAK=5e-7;RAMP=.05
DRAG=8*math.pi*MU/(RHO*A);XS=(.025,.05,.075);TIMES=tuple(.005*i for i in range(1,21));A_EULER=22.;N=512;M=256


def scalar_response(s,x):
    z=(RHO/A)*(s+DRAG);y=2*A*s/K;g=cmath.sqrt(z*y);zc=cmath.sqrt(z/y);zl=RP+RD/(1+s*RD*C)
    # Direct transmission matrix determines the outlet flow for unit inlet flow.
    ql=1/(cmath.cosh(g*L)+(zl/zc)*cmath.sinh(g*L))
    p=(zl*cmath.cosh(g*(L-x))+zc*cmath.sinh(g*(L-x)))*ql
    q=(cmath.cosh(g*(L-x))+(zl/zc)*cmath.sinh(g*(L-x)))*ql
    source=(QPEAK/RAMP)*(1-2*cmath.exp(-RAMP*s)+cmath.exp(-2*RAMP*s))/(s*s)
    return p*source,q*source


def invert(t,x):
    s=A_EULER/(2*t);p,q=scalar_response(s,x);sp=.5*p.real;sq=.5*q.real;ps=[sp];qs=[sq]
    for i in range(1,N+M+1):
        p,q=scalar_response(complex(A_EULER,2*math.pi*i)/(2*t),x);sign=-1 if i%2 else 1
        sp+=sign*p.real;sq+=sign*q.real;ps.append(sp);qs.append(sq)
    weights=[math.comb(M,j)/2.**M for j in range(M+1)]
    scale=math.exp(A_EULER/2)/t
    return scale*math.fsum(weights[j]*ps[N+j] for j in range(M+1)),scale*math.fsum(weights[j]*qs[N+j] for j in range(M+1))


def main(ref_path,out,setting='finer'):
    global N,M
    if setting not in ('finer','deep'):raise ValueError('invalid inversion setting')
    if setting=='deep':N,M=1024,512
    d=json.loads(ref_path.read_text());checks={'reference_status':d.get('status')=='qualified' and all(d['checks'].values()),
        'positions':d.get('x_m')==list(XS),'times':d.get('times_s')==list(TIMES),'settings':d.get('settings',{}).get(setting)==[22.,N,M]}
    if not all(checks.values()):raise ValueError('reference qualification or metadata mismatch')
    rows=d['reference_rows'][setting]
    if len(rows)!=len(TIMES) or any(len(row)!=6 or not all(math.isfinite(x) for x in row) for row in rows):raise ValueError('invalid reference rows')
    errors=[]
    for j,t in enumerate(TIMES):
        for i,x in enumerate(XS):
            p,q=invert(t,x);errors.append({'time_s':t,'x_m':x,'pressure_error_pa':abs(p-rows[j][i]),'flow_error_m3_s':abs(q-rows[j][3+i])})
    pmax=max(e['pressure_error_pa'] for e in errors);qmax=max(e['flow_error_m3_s'] for e in errors)
    checks.update({'independent_pressure':pmax<.002,'independent_flow':qmax<2e-11})
    result={'setting':setting,'reference_sha256':hashlib.sha256(ref_path.read_bytes()).hexdigest(),'status':'qualified' if all(checks.values()) else 'failed','checks':checks,'pressure_max_pa':pmax,'flow_max_m3_s':qmax,'points':errors,'method':'scalar hyperbolic transmission matrix, separate Euler summation'}
    with out.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:result[k] for k in ('status','checks','pressure_max_pa','flow_max_m3_s')},sort_keys=True))
    if result['status']!='qualified':raise SystemExit('independent reference audit failed; comparison withheld')

if __name__=='__main__':
    if len(sys.argv) not in (3,4):raise SystemExit('usage: audit_svoned_pulse_linear_reference.py REFERENCE NEW_REPORT [finer|deep]')
    main(Path(sys.argv[1]),Path(sys.argv[2]),sys.argv[3] if len(sys.argv)==4 else 'finer')
