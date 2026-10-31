#!/usr/bin/env python3
"""Qualify full cell-average profiles for the synthetic linear tube/RCR wave."""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
import reference_svoned_pulse_linear as base

SIZES=(100,200,400);TIMES=tuple(.005*i for i in range(1,21));SETTINGS={'fine':(22.,256,128),'finer':(22.,512,256),'deep':(22.,1024,512)}
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()


def main(previous, previous_audit, out):
    evidence=json.loads(Path('docs/evidence/svoned-pulse-linear-reference.json').read_text())
    if sha(Path(base.__file__))!=evidence['source_sha256']['scripts/reference_svoned_pulse_linear.py'] or sha(previous)!=evidence['local_artifact_sha256']['svoned-pulse-linear-reference-v3.json'] or sha(previous_audit)!=evidence['local_artifact_sha256']['svoned-pulse-linear-independent-deep-v1.json']:
        raise ValueError('prior source/reference/audit digest mismatch')
    ref=json.loads(previous.read_text());audit=json.loads(previous_audit.read_text())
    if ref.get('status')!='qualified' or not all(ref['checks'].values()) or audit.get('status')!='qualified' or not all(audit['checks'].values()) or audit.get('reference_sha256')!=sha(previous) or audit.get('setting')!='deep':raise ValueError('prior reference is not independently qualified')
    centers=np.concatenate([(.1/n)*(np.arange(n)+.5) for n in SIZES]);dx=np.concatenate([np.full(n,.1/n) for n in SIZES]);total=len(centers)
    def response(s):
        z=(base.RHO/base.A)*(s+base.DRAG);y=(2*base.A/base.K)*s;g=np.sqrt(z*y)
        u=g*dx/2.;average=np.sinh(u)/u
        p,q=base.transfer(s,centers);w=base.waveform(s)
        return np.concatenate((p*average*w,q*average*w))
    runs={name:[base.invert(response,t,setting).tolist() for t in TIMES] for name,setting in SETTINGS.items()}
    fine=np.asarray(runs['fine']);finer=np.asarray(runs['finer']);deep=np.asarray(runs['deep'])
    changes={'fine_finer_pressure_pa':float(np.max(np.abs(fine[:,:total]-finer[:,:total]))),'finer_deep_pressure_pa':float(np.max(np.abs(finer[:,:total]-deep[:,:total]))),
             'fine_finer_flow_m3_s':float(np.max(np.abs(fine[:,total:]-finer[:,total:]))),'finer_deep_flow_m3_s':float(np.max(np.abs(finer[:,total:]-deep[:,total:])))}
    previous_values=np.asarray(ref['reference_rows']['deep']);replay=np.asarray([base.invert(base.response,t,base.SETTINGS['deep']) for t in TIMES]);point_p=float(np.max(np.abs(previous_values[:,:3]-replay[:,:3])));point_q=float(np.max(np.abs(previous_values[:,3:]-replay[:,3:])))
    checks={'finite':bool(np.isfinite(deep).all()),'pressure_inversion':changes['finer_deep_pressure_pa']<.01,'flow_inversion':changes['finer_deep_flow_m3_s']<1e-10,'prior_pressure_replay':point_p<1e-9,'prior_flow_replay':point_q<1e-17}
    checks={k:bool(v) for k,v in checks.items()}
    result={'status':'qualified' if all(checks.values()) else 'failed','checks':checks,'sizes':SIZES,'times_s':TIMES,'settings':SETTINGS,'prior_reference_sha256':sha(previous),'prior_audit_sha256':sha(previous_audit),'point_replay_max_pressure_pa':point_p,'point_replay_max_flow_m3_s':point_q,'changes':changes,'rows':runs,'layout':'For each time row: pressures for grids 100,200,400 followed by flows for grids 100,200,400; within each grid, ascending cell index.','limitations':'Linearized reference, finite Fourier inversion; no nonlinear, patient or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({k:result[k] for k in ('status','checks','changes','point_replay_max_pressure_pa','point_replay_max_flow_m3_s')},sort_keys=True))
    if result['status']!='qualified':raise SystemExit('full reference failed qualification; comparison withheld')

if __name__=='__main__':
    if len(sys.argv)!=4:raise SystemExit('usage: reference_svoned_pulse_linear_cells.py PRIOR_REFERENCE PRIOR_AUDIT NEW_REPORT')
    main(*map(Path,sys.argv[1:]))
