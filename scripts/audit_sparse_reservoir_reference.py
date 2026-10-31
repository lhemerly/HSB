#!/usr/bin/env python3
"""Independently check fixed compact reservoir histories and reference gates."""
import hashlib
import json
import math
import struct
import sys
from pathlib import Path

import reference_pressure_reservoir as rk4

CASES=((8,91),(16,363),(32,1450),(16,726),(16,1452))
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def f32(x):return struct.unpack('<f',struct.pack('<f',x))[0]
WEIGHTS=[f32(1/3)]+[f32(1/18)]*6+[f32(1/36)]*12
def interior_mass(path,n,h):
    raw=path.read_bytes();expected=n*n*n*19*4
    if len(raw)!=expected:raise ValueError('population length')
    vals=struct.unpack('<'+'f'*(n*n*n*19),raw);total=0.
    for i in range(n*n*n):
        if i%n==0 or i%n==n-1:continue
        density=0.
        for q,w in enumerate(WEIGHTS):
            v=vals[i*19+q]+w
            if not math.isfinite(v) or v<=0:raise ValueError('invalid population')
            density+=v
        total+=density
    return total*1060.*h**3

def main():
    if len(sys.argv)!=3:raise ValueError('usage: audit_sparse_reservoir_reference.py RUN_DIR NEW_OUTPUT')
    root,out=map(Path,sys.argv[1:]);manifest=json.loads((root/'run.json').read_text());refpath=root/'reference.json';ref=json.loads(refpath.read_text())
    if not ref['passed'] or sha(refpath)!=manifest['reference_sha256']:raise ValueError('reference identity')
    refs={(r['n'],r['steps']):r for r in ref['cases']};results={};incomplete=[]
    for n,steps in CASES:
        r=refs[n,steps];independent=rk4.evolve(n,steps,64,32000);p0=r['initial_pressure_difference_pa'];q0=r['reference_flow_scale_m3_s']
        if not r['passed'] or max(abs(a['pressure_difference_pa']-b['pressure_difference_pa'])/p0 for a,b in zip(r['phases'],independent))>.001 or max(abs(a['midpoint_flow_m3_s']-b['midpoint_flow_m3_s'])/q0 for a,b in zip(r['phases'],independent))>.001:raise ValueError('reference recheck')
        tag=f'n{n}-{steps}';row=manifest['jobs'][tag];case=root/tag
        if row['exit_code']!=0 or row['stop_reason'] is not None:
            incomplete.append({'case':tag,'process':row,'failure_sha256':sha(case/'failure.json') if (case/'failure.json').exists() else None});continue
        report=json.loads((case/'report.json').read_text());records=report['records']
        if report['schema']!='sparse-reservoir-reference-case-v1' or report['clinical_validation'] or report['n']!=n or report['steps']!=steps or len(records)!=steps:raise ValueError('case report '+tag)
        h=.004/n;dt=.2/steps;initial=interior_mass(case/'initial.f32',n,h);final=interior_mass(case/'final.f32',n,h)
        if abs(initial-report['initial_interior_mass_kg'])>1e-12*initial:raise ValueError('initial mass '+tag)
        old=report['initial_volume_m3'];collision=0.;max_roundtrip=0.;max_global=0.
        for i,x in enumerate(records):
            if len(x['pressure_pa'])!=2 or len(x['volume_m3'])!=2 or len(x['port_mass_kg'])!=2 or len(x['port_nominal_m3_s'])!=2:raise ValueError('port counts')
            if not all(math.isfinite(v) and v>0 for v in x['volume_m3']) or abs(x['time_s']-(i+1)*dt)>1e-13:raise ValueError('step values')
            for j in (0,1):
                if abs((old[j]+x['port_mass_kg'][j]/1060.)-x['volume_m3'][j])>1e-20:raise ValueError('reservoir transfer')
                if abs((x['volume_m3'][j]-1e-4)/5e-7-x['pressure_pa'][j])>1e-10:raise ValueError('reservoir pressure')
                if abs(x['port_mass_kg'][j]/1060./dt-x['port_nominal_m3_s'][j])>1e-20:raise ValueError('nominal flow')
            old=x['volume_m3'];collision+=abs(x['collision_mass_change_kg']);max_roundtrip=max(max_roundtrip,x['pressure_residual_pa']);max_global=max(max_global,abs(x['global_mass_residual_kg']))
            if x['pressure_residual_pa']>1e-5 or x['probe_transfer_max_difference_kg']>1e-13:raise ValueError('step pressure/transfer')
        total0=initial+1060.*sum(report['initial_volume_m3']);net_collision=sum(x['collision_mass_change_kg'] for x in records)
        net=(final-initial)+1060.*(sum(records[-1]['volume_m3'])-sum(report['initial_volume_m3']))-net_collision
        if abs(net)/total0>1e-9 or max_global/total0>1e-9 or collision/initial>1e-8 or abs(collision/initial-report['relative_absolute_collision_source'])>1e-14:raise ValueError('mass/collision bounds')
        samples=[]
        for phase in r['phases']:
            x=records[phase['step']-1];pressure=x['pressure_pa'][0]-x['pressure_pa'][1];q_in=-x['port_nominal_m3_s'][0];q_out=x['port_nominal_m3_s'][1]
            samples.append({'step':phase['step'],'pressure_difference_pa':pressure,'reference_pressure_difference_pa':phase['pressure_difference_pa'],'inlet_m3_s':q_in,'outlet_m3_s':q_out,'reference_flow_m3_s':phase['midpoint_flow_m3_s']})
        pe=max(abs(x['pressure_difference_pa']-x['reference_pressure_difference_pa'])/p0 for x in samples)
        qe=max(max(abs(x['inlet_m3_s']-x['reference_flow_m3_s']),abs(x['outlet_m3_s']-x['reference_flow_m3_s']))/q0 for x in samples)
        results[tag]={'pressure_error':pe,'flow_error':qe,'initial_mass_kg':initial,'final_mass_kg':final,'net_global_residual_kg':net,'maximum_pressure_roundtrip_pa':max_roundtrip,'relative_absolute_collision_source':collision/initial,'samples':samples,'report_sha256':sha(case/'report.json'),'initial_sha256':sha(case/'initial.f32'),'final_sha256':sha(case/'final.f32')}
    gates={'complete':not incomplete and len(results)==5};differences={}
    if gates['complete']:
        p=[results[f'n{n}-{s}']['pressure_error'] for n,s in CASES[:3]];q=[results[f'n{n}-{s}']['flow_error'] for n,s in CASES[:3]]
        p0=refs[16,363]['initial_pressure_difference_pa'];q0=refs[16,363]['reference_flow_scale_m3_s']
        def final(s):return results[f'n16-{s}']['samples'][-1]
        differences={'pressure':[abs(final(a)['pressure_difference_pa']-final(b)['pressure_difference_pa'])/p0 for a,b in ((363,726),(726,1452))],
                     'flow':[abs(final(a)['outlet_m3_s']-final(b)['outlet_m3_s'])/q0 for a,b in ((363,726),(726,1452))]}
        gates.update({'fine_accuracy':p[2]<=.1 and q[2]<=.1,'pressure_refinement':p[0]>p[1]>p[2],'flow_refinement':q[0]>q[1]>q[2],
                      'pressure_sensitivity':differences['pressure'][1]<=.02 and differences['pressure'][1]<=differences['pressure'][0],
                      'flow_sensitivity':differences['flow'][1]<=.02 and differences['flow'][1]<=differences['flow'][0]})
    result={'schema':'sparse-reservoir-reference-audit-v1','audit_passed':True,'scientific_passed':all(gates.values()),'gates':gates,'time_differences':differences,'cases':results,'incomplete':incomplete,
            'reference_sha256':sha(refpath),'limitations':'Previously observed synthetic aligned channel; independent incompressible modal reference, no anatomical, 1D network, GPU or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'audit_passed':True,'scientific_passed':result['scientific_passed'],'gates':gates},allow_nan=False),flush=True)
if __name__=='__main__':main()
