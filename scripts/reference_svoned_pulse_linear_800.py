#!/usr/bin/env python3
"""Qualify an informed 800-cell extension of the linear tube pulse reference."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np
import reference_svoned_pulse_linear as base
import reference_svoned_pulse_linear_cells_deep as deep

TIMES=tuple(.005*i for i in range(1,21));sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()


def response(n):
    dx=.1/n;x=dx*(np.arange(n)+.5)
    def calc(s):
        z=(base.RHO/base.A)*(s+base.DRAG);y=(2*base.A/base.K)*s;g=np.sqrt(z*y);u=g*dx/2.;f=np.sinh(u)/u;p,q=base.transfer(s,x);w=base.waveform(s)
        return np.concatenate((p*f*w,q*f*w))
    return calc


def main(previous,previous_audit,out):
    e=json.loads(Path('docs/evidence/svoned-pulse-linear-full-profile.json').read_text());hashes=e['local_artifacts_sha256'];sources=e['source_sha256']
    for p,k in [(previous,'svoned-pulse-linear-cells-reference-deeper-v1.json'),(previous_audit,'svoned-pulse-linear-cells-independent-v1.json')]:
        if sha(p)!=hashes[k]:raise ValueError('prior artifact digest mismatch')
    for p,k in [(Path(base.__file__),'scripts/reference_svoned_pulse_linear.py'),(Path(deep.__file__),'scripts/reference_svoned_pulse_linear_cells_deep.py')]:
        if sha(p)!=sources[k]:raise ValueError('prior source digest mismatch')
    prior=json.loads(previous.read_text());audit=json.loads(previous_audit.read_text())
    if prior.get('status')!='qualified' or not all(prior['checks'].values()) or audit.get('status')!='qualified' or not all(audit['checks'].values()) or audit.get('reference_sha256')!=sha(previous):raise ValueError('prior reference is not qualified')
    old=np.asarray(prior['rows']['deepest']);replay=np.asarray([deep.invert(response(400),t,(22.,4096,2048)) for t in TIMES]);old400=np.concatenate((old[:,300:700],old[:,1000:1400]),axis=1)
    dp=float(np.max(np.abs(old400[:,:400]-replay[:,:400])));dq=float(np.max(np.abs(old400[:,400:]-replay[:,400:])))
    settings={'deeper':(22.,2048,1024),'deepest':(22.,4096,2048)};runs={name:[deep.invert(response(800),t,setting).tolist() for t in TIMES] for name,setting in settings.items()};a=np.asarray(runs['deeper']);b=np.asarray(runs['deepest']);p=float(np.max(np.abs(a[:,:800]-b[:,:800])));q=float(np.max(np.abs(a[:,800:]-b[:,800:])))
    checks={'finite':bool(np.isfinite(b).all()),'prior_pressure_replay':dp<1e-9,'prior_flow_replay':dq<1e-17,'pressure_inversion':p<.005,'flow_inversion':q<5e-11};checks={k:bool(v) for k,v in checks.items()}
    r={'status':'qualified' if all(checks.values()) else 'failed','checks':checks,'cells':800,'times_s':TIMES,'settings':settings,'prior_reference_sha256':sha(previous),'prior_audit_sha256':sha(previous_audit),'prior_replay_pressure_pa':dp,'prior_replay_flow_m3_s':dq,'inversion_pressure_difference_pa':p,'inversion_flow_difference_m3_s':q,'rows':runs,'layout':'For each time: 800 pressures followed by 800 flows in ascending cell order.','limitations':'Linearized, informed numerical control; not a nonlinear or clinical reference.'}
    with out.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:r[k] for k in ('status','checks','prior_replay_pressure_pa','prior_replay_flow_m3_s','inversion_pressure_difference_pa','inversion_flow_difference_m3_s')},sort_keys=True))
    if r['status']!='qualified':raise SystemExit('800-cell reference failed; comparison withheld')

if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: reference_svoned_pulse_linear_800.py PRIOR_REFERENCE PRIOR_AUDIT NEW_REPORT')
    main(*map(Path,sys.argv[1:]))
