#!/usr/bin/env python3
"""Independently audit synthetic four-chamber volume-balance arithmetic."""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main(run, cycle, balance):
    receipt=json.loads((run/'execution.json').read_text())
    cycle_report=json.loads((cycle/'cardiac-cycle.json').read_text())
    report=json.loads((balance/'cardiac-balance.json').read_text())
    case=json.loads((run/'case.json').read_text())
    assert receipt['status']=='passed'
    assert sha(run/'execution.json')==report['run_receipt_sha256']==cycle_report['run_receipt_sha256']
    assert sha(run/'case.json')==report['case_sha256']==receipt['case_sha256']
    assert sha(run/'output.csv')==report['output_sha256']==receipt['result']['csv_sha256']
    assert sha(cycle/'cardiac-cycle.json')==report['cycle_report_sha256']
    assert sha(cycle/'cycle.csv')==report['cycle_csv_sha256']==cycle_report['cycle_csv_sha256']
    assert sha(balance/'balance.csv')==report['balance_csv_sha256']
    assert report['fields_asserted']=={'volume':'Vc:left_ventricle','inflow':'flow:mitral:left_ventricle','outflow':'flow:left_ventricle:aortic'}
    assert report['inflow_sign']==1 and report['outflow_sign']==1 and report['flow_time_to_volume']==1
    period=case['simulation_parameters']['cardiac_period'];start=29*period;end=30*period
    names=report['fields_asserted'];data={v:[] for v in names.values()}
    with (run/'output.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            if row['name'] in data:
                t=float(row['time'])
                if start<=t<=end:
                    data[row['name']].append((t,float(row['y'])))
    assert all(len(v)==689 for v in data.values())
    with (balance/'balance.csv').open(newline='') as f:
        rows=list(csv.DictReader(f))
    assert len(rows)==688
    volume=data[names['volume']];inflow=data[names['inflow']];outflow=data[names['outflow']]
    total_in=total_out=cumulative=sum_abs=0.;errors=[];max_cumulative=0.
    for i,row in enumerate(rows):
        t0,v0=volume[i];t1,v1=volume[i+1]
        assert (inflow[i][0],outflow[i][0],inflow[i+1][0],outflow[i+1][0])==(t0,t0,t1,t1)
        q0=inflow[i][1];q1=inflow[i+1][1];o0=outflow[i][1];o1=outflow[i+1][1]
        dt=t1-t0;vi=(q0+q1)*.5*dt;vo=(o0+o1)*.5*dt;dv=v1-v0;res=dv-(vi-vo)
        total_in+=vi;total_out+=vo;cumulative+=res;sum_abs+=abs(res);max_cumulative=max(max_cumulative,abs(cumulative));errors.append(res)
        expected={'time_start':t0,'time_end':t1,'volume_start':v0,'volume_end':v1,'inflow_start':q0,'inflow_end':q1,'outflow_start':o0,'outflow_end':o1,'inflow_volume':vi,'outflow_volume':vo,'volume_change':dv,'residual':res,'cumulative_residual':cumulative}
        assert all(math.isclose(float(row[k]),v,rel_tol=1e-12,abs_tol=1e-10) for k,v in expected.items())
    delta=volume[-1][1]-volume[0][1];endpoint=delta-(total_in-total_out)
    expected={'integrated_inflow_volume':total_in,'integrated_outflow_volume':total_out,'volume_change':delta,'endpoint_residual':endpoint,'sum_interval_residuals':cumulative,'max_absolute_interval_residual':max(map(abs,errors)), 'rms_interval_residual':math.sqrt(sum(x*x for x in errors)/len(errors)), 'sum_absolute_interval_residuals':sum_abs, 'max_absolute_cumulative_residual':max_cumulative}
    result=report['result'];assert result['interval_count']==688
    assert all(math.isclose(result[k],v,rel_tol=1e-11,abs_tol=1e-10) for k,v in expected.items())
    assert sum_abs>abs(endpoint)*1000
    print(json.dumps({'status':'passed','intervals':len(rows),'endpoint_residual':endpoint,'max_absolute_interval_residual':max(map(abs,errors)),
                      'sum_absolute_interval_residuals':sum_abs,'max_absolute_cumulative_residual':max_cumulative,
                      'scope':'synthetic sampled 0D balance, caller-assumed units; not physiological or clinical validation'},indent=2))


if __name__=='__main__':
    if len(sys.argv)!=4:
        raise SystemExit('usage: audit_cardiac_balance_demo.py RUN_DIR CYCLE_DIR BALANCE_DIR')
    main(*map(Path,sys.argv[1:]))
