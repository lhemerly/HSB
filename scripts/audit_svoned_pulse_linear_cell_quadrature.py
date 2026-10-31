#!/usr/bin/env python3
"""Gauss-Legendre check of the synthetic linear cell-average transfer."""
import json
import sys
from pathlib import Path
import numpy as np
import reference_svoned_pulse_linear as base

if len(sys.argv)!=2:raise SystemExit('usage: audit_svoned_pulse_linear_cell_quadrature.py NEW_REPORT')
nodes,weights=np.polynomial.legendre.leggauss(32);errors=[]
for s in (80+0j,300+500j,500+3000j):
    z=(base.RHO/base.A)*(s+base.DRAG);y=(2*base.A/base.K)*s;g=np.sqrt(z*y)
    for n in (100,200,400):
        dx=base.L/n
        for i in (0,n//4,n//2,3*n//4,n-1):
            center=(i+.5)*dx;factor=np.sinh(g*dx/2)/(g*dx/2);p,q=base.transfer(s,np.array([center]));pg,qg=base.transfer(s,center+nodes*dx/2)
            ep=float(abs(p[0]*factor-np.dot(weights,pg)/2)/max(1.,abs(p[0]*factor)))
            eq=float(abs(q[0]*factor-np.dot(weights,qg)/2)/max(1.,abs(q[0]*factor)))
            errors.append({'s_real':s.real,'s_imag':s.imag,'cells':n,'cell':i,'pressure_relative':ep,'flow_relative':eq})
maxp=max(x['pressure_relative'] for x in errors);maxq=max(x['flow_relative'] for x in errors);checks={'pressure':maxp<1e-11,'flow':maxq<1e-11,'count':len(errors)==45};r={'status':'passed' if all(checks.values()) else 'failed','checks':checks,'max_pressure_relative':maxp,'max_flow_relative':maxq,'cases':errors}
with Path(sys.argv[1]).open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
print(json.dumps({k:r[k] for k in ('status','checks','max_pressure_relative','max_flow_relative')},sort_keys=True))
if r['status']!='passed':raise SystemExit('cell-transfer quadrature audit failed')
