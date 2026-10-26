#!/usr/bin/env python3
"""Recompute the exploratory pressure-time diagnostic without changing its gate."""
import argparse
import hashlib
import json
from pathlib import Path
import time

import numpy as np

H,RHO,NU,A=.004,1060.,.004/1060.,.005


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def audit(root,output):
    started=time.monotonic();report=json.loads((root/'diagnostic.json').read_text())
    assert report['diagnostic_completed'] and report['failed_benchmark_still_failed']
    assert not report['benchmark_gates_changed'] and not report['causal_mechanism_proven']
    for p,h in report['source_sha256'].items():assert sha(root/'sources'/p)==h
    for p,h in report['output_sha256'].items():assert sha(root/p)==h
    failed=Path('data/direct-flow-validation/beltrami-v1');contract=json.loads((root/'contract.json').read_text())
    assert sha(failed/'results.json')==contract['failed_benchmark_sha256']
    assert not json.loads((failed/'results.json').read_text())['passed_all_declared_gates']
    old=Path('data/direct-flow-validation/pressure-diagnostic-v1')
    before=json.loads((old/'diagnostic.json').read_text());assert before['diagnostic_completed']
    assert sha(root/'pressure_trace')==report['binary_sha256']
    checks=['all_source_output_and_failed_benchmark_hashes'];results=[]
    for n,steps in [(8,23),(16,91),(32,363)]:
        trace=json.loads((root/str(n)/'trace.json').read_text())
        previous=json.loads((old/str(n)/'trace.json').read_text())
        expected=sorted({(i*steps+20)//40 for i in range(41)})
        assert [f['step'] for f in trace['frames']]==[f['step'] for f in previous['frames']]==expected
        rows=[r for r in report['frames'] if r['n']==n];assert len(rows)==len(expected)
        angle=(np.arange(n)+.5)*2*np.pi/n
        z,y,x=np.meshgrid(angle,angle,angle,indexing='ij');base=np.stack([
            np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)],axis=-1)
        dt=.05/steps; cs=(H/n)/(np.sqrt(3)*dt);period=(H/np.sqrt(2))/cs
        times=[];signal=[]
        for frame,row in zip(trace['frames'],rows,strict=True):
            step=frame['step'];t=step*dt
            assert abs(t-frame['time_s'])<1e-15 and row['step']==step
            for key in ['velocity','density']:
                assert sha(root/str(n)/frame[key])==sha(old/str(n)/frame[key])
            rho=np.fromfile(root/str(n)/frame['density'],dtype='<f8').reshape(n,n,n)
            velocity=np.fromfile(root/str(n)/frame['velocity'],dtype='<f8').reshape(n,n,n,3)
            u=A*np.exp(-NU*(2*np.pi/H)**2*t)*base
            p_ref=-.5*RHO*(np.sum(u*u,axis=-1)-np.mean(np.sum(u*u,axis=-1)))
            p=(cs*cs)*(rho-rho.mean());reference_norm=np.linalg.norm(p_ref)
            alpha=float(np.sum(p*p_ref)/np.sum(p_ref*p_ref))
            error=float(np.linalg.norm(p-p_ref)/reference_norm)
            orthogonal=float(np.linalg.norm(p-alpha*p_ref)/reference_norm)
            vel_error=float(np.linalg.norm(velocity-u)/np.linalg.norm(u))
            np.testing.assert_allclose([alpha,error,orthogonal,vel_error],
                [row['pressure_projection_multiplier'],row['pressure_relative_l2'],
                 row['pressure_orthogonal_relative_l2'],row['velocity_relative_l2']],rtol=1e-12,atol=1e-13)
            times.append(t);signal.append(alpha-1)
        times=np.array(times);signal=np.array(signal)
        baseline=np.column_stack([np.ones(len(times)),times/.05])
        full=np.column_stack([baseline,np.cos(2*np.pi*times/period),np.sin(2*np.pi*times/period)])
        qb,_=np.linalg.qr(baseline,mode='reduced');qf,_=np.linalg.qr(full,mode='reduced')
        b=signal-qb@(qb.T@signal);f=signal-qf@(qf.T@signal)
        explained=float(1-np.dot(f,f)/np.dot(b,b))
        summary=next(s for s in report['summaries'] if s['n']==n)
        np.testing.assert_allclose(period,summary['acoustic_period_s'],rtol=1e-14,atol=1e-16)
        np.testing.assert_allclose(explained,summary['predicted_frequency_fit_variance_explained'],rtol=1e-11,atol=1e-12)
        original=failed/f'beltrami-{n}-{steps}-cpu'
        final=trace['frames'][-1]
        assert sha(root/str(n)/final['velocity'])==sha(original/'velocity.f64')
        assert sha(root/str(n)/final['density'])==sha(original/'density.f64')
        results.append({'n':n,'frames':len(rows),'acoustic_period_s':period,'variance_explained':explained,
                        'final_pressure_relative_l2':rows[-1]['pressure_relative_l2']})
    checks+=['all_106_sampled_frames_bitwise_equal_to_initial_trace','all_pressure_velocity_metrics_recomputed',
             'independent_qr_acoustic_frequency_fit','all_three_final_states_match_frozen_failed_runs']
    result={'schema':'hemo-pressure-diagnostic-independent-audit-v1','passed':True,'checks':checks,
            'script_sha256':sha(__file__),'diagnostic_sha256':sha(root/'diagnostic.json'),'cases':results,
            'diagnostic_exploratory_after_failure':True,'failed_benchmark_still_failed':True,
            'causal_mechanism_proven':False,'benchmark_gates_changed':False,'upload_or_publication':False,
            'wall_seconds':time.monotonic()-started}
    with output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':True,'checks':len(checks),'frames':sum(x['frames'] for x in results)}))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();audit(args.root,args.output)
