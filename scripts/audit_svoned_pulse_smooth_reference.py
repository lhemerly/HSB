#!/usr/bin/env python3
"""Audit smooth tube reference using scalar hyperbolic edge integrals."""
import cmath,hashlib,json,math,sys
from pathlib import Path
import audit_svoned_pulse_linear_cells as scalar

SIZES=(100,200,400,800);TIMES=tuple(.005*i for i in range(1,21));T=.1;PEAK=5e-7
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def integral(s,n,index):
    z=scalar.RHO/scalar.A*(s+scalar.DRAG);y=2*scalar.A*s/scalar.K;g=cmath.sqrt(z*y);zc=cmath.sqrt(z/y);zl=scalar.RP+scalar.RD/(1+s*scalar.RD*scalar.C)
    ql=1/(cmath.cosh(g*scalar.L)+(zl/zc)*cmath.sinh(g*scalar.L));dx=scalar.L/n;x0=dx*index;x1=dx*(index+1);u0=g*(scalar.L-x0);u1=g*(scalar.L-x1)
    sh=(cmath.sinh(u0)-cmath.sinh(u1))/(g*dx);ch=(cmath.cosh(u0)-cmath.cosh(u1))/(g*dx);omega=2*math.pi/T
    source=PEAK/2*(1-cmath.exp(-s*T))*(1/s-s/(s*s+omega*omega))
    return ql*(zl*sh+zc*ch)*source,ql*(sh+(zl/zc)*ch)*source

def main(ref,out):
    e=json.loads(Path('docs/evidence/svoned-pulse-linear-full-profile.json').read_text())['source_sha256']
    if sha(Path(scalar.__file__))!=e['scripts/audit_svoned_pulse_linear_cells.py']:raise ValueError('prior scalar source digest mismatch')
    d=json.loads(ref.read_text());rows=d['rows']['deepest'];total=sum(SIZES)
    if d.get('status')!='qualified' or not all(d['checks'].values()) or d.get('sizes')!=list(SIZES) or d.get('times_s')!=list(TIMES) or d.get('settings',{}).get('deepest')!=[22.,4096,2048] or len(rows)!=20 or any(len(row)!=total*2 or not all(math.isfinite(x) for x in row) for row in rows):raise ValueError('invalid reference')
    scalar.scalar_integral=integral;cases=[];offset=0
    for n in SIZES:
        for i in (0,n//4,n//2,3*n//4,n-1):
            for j,t in enumerate(TIMES):
                p,q=scalar.invert(t,n,i);cases.append({'cells':n,'cell':i,'time_s':t,'pressure_error_pa':abs(p-rows[j][offset+i]),'flow_error_m3_s':abs(q-rows[j][total+offset+i])})
        offset+=n
    dp=max(c['pressure_error_pa'] for c in cases);dq=max(c['flow_error_m3_s'] for c in cases);checks={'pressure':dp<.002,'flow':dq<2e-11,'count':len(cases)==400}
    r={'status':'qualified' if all(checks.values()) else 'failed','checks':checks,'reference_sha256':sha(ref),'pressure_max_pa':dp,'flow_max_m3_s':dq,'cases':cases,'limitations':'Same linearized equations and Euler inversion family; no clinical validation.'}
    with out.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:r[k] for k in ('status','checks','pressure_max_pa','flow_max_m3_s')}))
    if r['status']!='qualified':raise SystemExit('independent audit failed')
if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: audit_svoned_pulse_smooth_reference.py REF NEW_REPORT')
    main(Path(sys.argv[1]),Path(sys.argv[2]))
