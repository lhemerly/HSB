#!/usr/bin/env python3
"""Deeper inversion of the retained failed full-cell linear tube reference."""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
import reference_svoned_pulse_linear as base

SIZES=(100,200,400);TIMES=tuple(.005*i for i in range(1,21));SETTINGS={'replay':(22.,1024,512),'deeper':(22.,2048,1024),'deepest':(22.,4096,2048)}
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()


def weights(m):
    # Normalize from the central binomial coefficient: no huge integers or
    # powers of two and no underflow-driven loss of central probability.
    w=np.zeros(m+1);mid=m//2;w[mid]=1.
    for j in range(mid,0,-1):w[j-1]=w[j]*j/(m-j+1)
    for j in range(mid,m):w[j+1]=w[j]*(m-j)/(j+1)
    w/=np.sum(w)
    if abs(float(np.sum(w))-1.)>1e-14 or not np.all(np.isfinite(w)) or np.min(w)<0:raise ValueError('invalid Euler weights')
    return w


def invert(f,t,setting):
    a,n,m=setting;w=weights(m);partial=np.real(np.asarray(f(a/(2*t)),dtype=complex))*.5;partials=[partial.copy()]
    for i in range(1,n+m+1):
        partial=partial+(-1.)**i*np.real(np.asarray(f((a+2j*math.pi*i)/(2*t)),dtype=complex));partials.append(partial.copy())
    return math.exp(a/2)/t*np.tensordot(w,np.asarray(partials[n:n+m+1]),axes=(0,0))


def main(prior,out):
    if sha(prior)!='4e386cb3fb684e43c4c300ba5bcfd8f89361d1b938e97362c5b940b435ab284f' or sha(Path(base.__file__))!='d2261de3e57fbfa05f72298c0e15599246a4e76b36b4d90c31133c1aa60b13e7':raise ValueError('prior reference/source digest mismatch')
    original=json.loads(prior.read_text());
    if original.get('status')!='failed' or original['checks']['pressure_inversion'] or original['checks']['flow_inversion'] or original['sizes']!=list(SIZES) or original['times_s']!=list(TIMES):raise ValueError('prior reference state mismatch')
    centers=np.concatenate([(.1/n)*(np.arange(n)+.5) for n in SIZES]);dx=np.concatenate([np.full(n,.1/n) for n in SIZES]);total=len(centers)
    def response(s):
        z=(base.RHO/base.A)*(s+base.DRAG);y=(2*base.A/base.K)*s;g=np.sqrt(z*y);u=g*dx/2.;factor=np.sinh(u)/u;p,q=base.transfer(s,centers);wave=base.waveform(s)
        return np.concatenate((p*factor*wave,q*factor*wave))
    runs={name:[invert(response,t,setting).tolist() for t in TIMES] for name,setting in SETTINGS.items()}
    prev=np.asarray(original['rows']['deep']);replay=np.asarray(runs['replay']);d=np.asarray(runs['deeper']);e=np.asarray(runs['deepest'])
    diffs={'replay_pressure_pa':float(np.max(np.abs(prev[:,:total]-replay[:,:total]))),'replay_flow_m3_s':float(np.max(np.abs(prev[:,total:]-replay[:,total:]))),
           'deep_deeper_pressure_pa':float(np.max(np.abs(replay[:,:total]-d[:,:total]))),'deeper_deepest_pressure_pa':float(np.max(np.abs(d[:,:total]-e[:,:total]))),
           'deep_deeper_flow_m3_s':float(np.max(np.abs(replay[:,total:]-d[:,total:]))),'deeper_deepest_flow_m3_s':float(np.max(np.abs(d[:,total:]-e[:,total:])))}
    checks={'finite':bool(np.isfinite(e).all()),'replay_pressure':diffs['replay_pressure_pa']<1e-9,'replay_flow':diffs['replay_flow_m3_s']<1e-17,
            'inversion_pressure':diffs['deeper_deepest_pressure_pa']<.005 and diffs['deeper_deepest_pressure_pa']<=diffs['deep_deeper_pressure_pa'],
            'inversion_flow':diffs['deeper_deepest_flow_m3_s']<5e-11 and diffs['deeper_deepest_flow_m3_s']<=diffs['deep_deeper_flow_m3_s']}
    result={'status':'qualified' if all(checks.values()) else 'failed','checks':{k:bool(v) for k,v in checks.items()},'prior_reference_sha256':sha(prior),'sizes':SIZES,'times_s':TIMES,'settings':SETTINGS,'changes':diffs,'rows':runs,'layout':'Each time row: pressures grids 100,200,400 then flows grids 100,200,400; ascending cell index.','limitations':'Informed finer inversion of a linearized synthetic model; no nonlinear, anatomical or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:result[k] for k in ('status','checks','changes')},sort_keys=True))
    if result['status']!='qualified':raise SystemExit('deeper reference failed qualification; comparison withheld')

if __name__=='__main__':
    if len(sys.argv)!=3:raise SystemExit('usage: reference_svoned_pulse_linear_cells_deep.py FAILED_REFERENCE NEW_REPORT')
    main(Path(sys.argv[1]),Path(sys.argv[2]))
