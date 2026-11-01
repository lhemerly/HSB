#!/usr/bin/env python3
"""Independently audit the synthetic four-chamber final-cycle report."""
import csv
import hashlib
import json
import math
import sys
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(run, report_dir):
    receipt=json.loads((run/'execution.json').read_text())
    case=json.loads((run/'case.json').read_text())
    report=json.loads((report_dir/'cardiac-cycle.json').read_text())
    assert receipt['status']=='passed' and report['case_sha256']==sha(run/'case.json')==receipt['case_sha256']
    assert report['run_receipt_sha256']==sha(run/'execution.json')
    assert report['output_sha256']==sha(run/'output.csv')==receipt['result']['csv_sha256']
    assert report['cycle_csv_sha256']==sha(report_dir/'cycle.csv')
    assert report['chamber_asserted']=='left_ventricle'
    names={'volume':'Vc:left_ventricle','pressure':'pressure:left_ventricle:aortic','flow':'flow:left_ventricle:aortic'}
    assert report['fields_asserted']==names
    period=case['simulation_parameters']['cardiac_period']
    start=29*period; end=30*period
    assert report['cycle_start']==start and abs(report['actual_cycle_end']-end)<1e-12
    fields={name:[] for name in names.values()}
    with (run/'output.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            if row['name'] in fields:
                t=float(row['time'])
                if start<=t<=end:
                    fields[row['name']].append((t,float(row['y'])))
    with (report_dir/'cycle.csv').open(newline='') as f:
        cycle=list(csv.DictReader(f))
    assert len(cycle)==689 and all(len(v)==689 for v in fields.values())
    samples=[]
    for i,row in enumerate(cycle):
        t=float(row['time']); vals={k:float(row[k]) for k in names}
        assert all(fields[name][i]==(t,vals[key]) for key,name in names.items())
        samples.append((t,vals['volume'],vals['pressure'],vals['flow']))
    assert samples[0][0]==start and abs(samples[-1][0]-end)<1e-12
    minv=min(samples,key=lambda x:x[1]);maxv=max(samples,key=lambda x:x[1])
    minp=min(samples,key=lambda x:x[2]);maxp=max(samples,key=lambda x:x[2])
    r=report['result']
    assert r['samples_in_window']==len(samples)
    for key,item in [('volume_minimum',minv),('volume_maximum',maxv)]:
        assert r[key]['time']==item[0] and r[key]['value']==item[1] and r[key]['pressure_at_time']==item[2]
    assert r['pressure_minimum']=={'time':minp[0],'value':minp[2]}
    assert r['pressure_maximum']=={'time':maxp[0],'value':maxp[2]}
    swing=maxv[1]-minv[1]
    assert math.isclose(r['volume_swing'],swing,rel_tol=1e-14)
    assert math.isclose(r['volume_swing_fraction_percent'],100*swing/maxv[1],rel_tol=1e-14)
    pos=0.;neg=0.
    for a,b in zip(samples,samples[1:]):
        dt=b[0]-a[0];q0=a[3];q1=b[3]
        if q0*q1>=0:
            area=.5*(q0+q1)*dt
            if area>=0:pos+=area
            else:neg-=area
        else:
            cross=abs(q0)/(abs(q0)+abs(q1)); first=.5*abs(q0)*dt*cross;second=.5*abs(q1)*dt*(1-cross)
            if q0>0:pos+=first;neg+=second
            else:neg+=first;pos+=second
    assert math.isclose(r['forward_flow_integral'],pos,rel_tol=1e-13,abs_tol=1e-12)
    assert math.isclose(r['reverse_flow_integral_magnitude'],neg,rel_tol=1e-13,abs_tol=1e-12)
    assert math.isclose(r['net_flow_integral'],pos-neg,rel_tol=1e-13,abs_tol=1e-12)
    print(json.dumps({'status':'passed','samples':len(samples),'volume_swing':swing,'volume_swing_fraction_percent':100*swing/maxv[1],
                      'forward_flow_integral':pos,'reverse_flow_integral_magnitude':neg,'net_flow_integral':pos-neg,
                      'scope':'synthetic 0D model in unverified units; not physiological or clinical validation'},indent=2))


if __name__=='__main__':
    if len(sys.argv)!=3:
        raise SystemExit('usage: audit_four_chamber_cycle.py RUN_DIR REPORT_DIR')
    main(*map(Path,sys.argv[1:]))
