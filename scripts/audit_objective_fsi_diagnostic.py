#!/usr/bin/env python3
"""Check recorded objective FSI fixed-point iterates and pressure-probe accounting."""
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)!=4:raise SystemExit('usage: audit_objective_fsi_diagnostic.py ITERATE_JSON PRESSURE_JSON OUTPUT_JSON')
    first=Path(sys.argv[1]).read_bytes();second=Path(sys.argv[2]).read_bytes();d=json.loads(first);q=json.loads(second)
    assert d['diagnostic']['status']==q['diagnostic']['status']=='prefix_only'
    assert d['observations']==q['observations'] and len(d['observations'])==8
    reports=[]
    for probe in d['diagnostic']['probes']:
        iterations=probe['iterations']; assert iterations and len(iterations)<=50
        residuals=[];max_residual_error=0.;max_update_error=0.;max_factor_error=0.;raw_negative=0
        for i,event in enumerate(iterations):
            assert event['iteration']==i+1
            guess=np.asarray(event['guess']);candidate=np.asarray(event['candidate']);r=candidate-guess
            residuals.append(r)
            err=abs(float(np.max(np.abs(r)))-event['residual_m']);max_residual_error=max(max_residual_error,err)
            assert err<1e-25
            assert event['objective_corrected'] is True and 0<=event['objective_correction_gain']<=10.
            if event['check']=='Displacement': assert event['residual_m']>event['tolerance_m'] and event['wall_mismatch_m_s'] is None
            elif event['check']=='KinematicsPassed': assert event['residual_m']<=event['tolerance_m'] and event['wall_mismatch_m_s']<=1e-9
            else: raise AssertionError(event['check'])
            if i:
                previous=residuals[i-1];scale=max(float(np.max(np.abs(previous))),float(np.max(np.abs(r))))
                if scale>0:
                    delta=r/scale-previous/scale
                    numerator=float(np.sum((previous/scale)*delta));denominator=float(np.sum(delta*delta))
                    if denominator>1e-24:
                        raw=-event['relaxation_factor']*numerator/denominator
                        if raw<0:raw_negative+=1
                        if i+1<len(iterations):
                            factor=max(0.001,min(1.,raw));actual=iterations[i+1]['relaxation_factor']
                            max_factor_error=max(max_factor_error,abs(factor-actual));assert abs(factor-actual)<1e-9
            if i+1<len(iterations):
                actual=np.asarray(iterations[i+1]['guess']);factor=iterations[i+1]['relaxation_factor']
                error=float(np.max(np.abs(actual-(guess+factor*r))));max_update_error=max(max_update_error,error);assert error<1e-25
        reports.append({'axis':probe['axis'],'result':probe['result'],'iterations':len(iterations),
            'first_residual_m':iterations[0]['residual_m'],'last_residual_m':iterations[-1]['residual_m'],
            'negative_raw_aitken_estimates':raw_negative,'maximum_correction_gain':max(x['objective_correction_gain'] for x in iterations),
            'maximum_residual_reconstruction_error_m':max_residual_error,'maximum_update_error_m':max_update_error,
            'maximum_relaxation_factor_error':max_factor_error,'checks':dict(Counter(x['check'] for x in iterations))})
    assert reports[0]['result']['status']=='rejected' and reports[0]['iterations']==50
    assert all(r['result']['status']=='accepted' for r in reports[1:])
    events=q['diagnostic']['pressure_probes']; assert [e['fsi_evaluations'] for e in events]==list(range(1,len(events)+1))
    assert events[0]['error']=='Numerical("FSI coupling did not converge")' and events[1]['error'] is None
    assert events[-1]['error']=='InvalidInput("objective step correction gain")'
    assert all(events[i]['network_evaluations']<=events[i]['fsi_evaluations'] for i in range(len(events)))
    result={'iteration_trace_sha256':hashlib.sha256(first).hexdigest(),'pressure_trace_sha256':hashlib.sha256(second).hexdigest(),
        'prefix_steps':len(d['observations']),'probes':reports,'pressure_probe_count':len(events),
        'pressure_result':q['diagnostic']['pressure_result'],'numpy_version':np.__version__,
        'scope':'Synthetic failing pressure iteration; arithmetic reconstruction and accounting only. No proof of a physical root or general stability.'}
    Path(sys.argv[3]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
    print('independent objective FSI iteration audit passed')


if __name__=='__main__':main()
