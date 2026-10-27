#!/usr/bin/env python3
"""Independent spectral reference for a frozen new mixed periodic velocity."""
import argparse
import json
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import audit_mixed_flow_reference as sampling
import mixed_flow_spectral_reference as spectral
import validate_synthetic_shunt as bounded

PLAN=Path('docs/density-relaxed-holdout-plan.md')
PRIOR=Path('data/direct-flow-validation/mixed-reference-audit-v2.json')
AMPLITUDE=.0045


def initial(n):
    q=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(q,q,q,indexing='ij')
    return AMPLITUDE*np.stack((np.sin(z)+.25*np.cos(2*y),.75*np.sin(x)+.2*np.cos(2*z),
                               .4*np.sin(y)+.3*np.cos(2*x)),axis=-1)


def worker(n,steps,out):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic();grid=spectral.Spectral(n)
    raw=grid.fft(initial(n));div0=grid.divergence(raw);final=grid.advance(grid.project(raw),steps)
    velocity=grid.ifft(final);pressure=grid.pressure(final)
    velocity.astype('<f8').tofile(out/'velocity.f64');pressure.astype('<f8').tofile(out/'pressure.f64')
    result={'n':n,'steps':steps,'initial_divergence':div0,'final_divergence':grid.divergence(final),
      'finite':bool(np.isfinite(velocity).all() and np.isfinite(pressure).all()),'mean_pressure_pa':float(np.mean(pressure)),
      'output_sha256':{'velocity.f64':bounded.sha(out/'velocity.f64'),'pressure.f64':bounded.sha(out/'pressure.f64')},
      'wall_s':time.monotonic()-start}
    (out/'report.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps(result),flush=True)


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False);prior=json.loads(PRIOR.read_text())
    if not prior['passed'] or prior['source_sha256']['solver']!=bounded.sha(Path(spectral.__file__)) or prior['source_sha256']['audit']!=bounded.sha(Path(sampling.__file__)):raise RuntimeError('prior spectral audit or source mismatch')
    paths=[PLAN,Path('scripts/holdout_flow_reference.py'),Path('scripts/mixed_flow_spectral_reference.py'),
           Path('scripts/audit_mixed_flow_reference.py'),Path('scripts/validate_synthetic_shunt.py'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    hashes={str(p):bounded.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    runs=[];arrays={};issues=[]
    for n,s in ((48,40),(48,80),(72,40)):
        name=f'ref-{n}-{s}';target=out/name;cmd=[sys.executable,str(Path(__file__)), '--worker',str(n),str(s),str(target)]
        row=bounded.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800)
        row['report']=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None;runs.append(row)
        if row['exit_code']!=0 or not row['resource_passed'] or row['report'] is None:
            issues.append('run '+name);continue
        r=row['report']
        if not r['finite'] or r['initial_divergence']>1e-10 or r['final_divergence']>1e-10 or abs(r['mean_pressure_pa'])>1e-12:issues.append('field '+name)
        fields={}
        for field,shape in [('velocity',(n,n,n,3)),('pressure',(n,n,n))]:
            path=target/(field+'.f64')
            if bounded.sha(path)!=r['output_sha256'][field+'.f64']:raise RuntimeError('output hash')
            fields[field],imag=sampling.sample_centers(np.fromfile(path,dtype='<f8').reshape(shape),24)
            if imag>1e-10:issues.append('resampling '+name)
        arrays[name]=fields
        print(json.dumps({'case':name,'wall_s':row['wall_s'],'status':row['exit_code']}),flush=True)
    differences={}
    if len(arrays)==3:
        for field in ('velocity','pressure'):
            a=arrays['ref-48-40'][field];b=arrays['ref-48-80'][field];c=arrays['ref-72-40'][field];denom=np.linalg.norm(b)
            temporal=float(np.linalg.norm(a-b)/denom);spatial=float(np.linalg.norm(a-c)/denom);bound=.001 if field=='velocity' else .005
            differences[field]={'40_to_80':temporal,'48_to_72_at_40':spatial,'passed':temporal<=bound and spatial<=bound}
            if not differences[field]['passed']:issues.append(field+' refinement')
    else:issues.append('incomplete reference')
    assert all(bounded.sha(p)==h for p,h in hashes.items())
    result={'schema':'density-relaxed-holdout-reference-v1','passed':not issues,'issues':issues,'runs':runs,'differences':differences,
      'source_sha256':hashes,'previous_spectral_audit_sha256':bounded.sha(PRIOR),'wall_s':time.monotonic()-start,
      'original_beltrami_failed':True,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'issues':issues,'differences':differences}),flush=True)
    return result['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path);p.add_argument('--worker',nargs=3);a=p.parse_args()
    if a.worker:
        n,s,output=a.worker;worker(int(n),int(s),Path(output))
    elif a.output:
        raise SystemExit(0 if main(a.output) else 2)
    else:raise SystemExit('provide --output or --worker')
