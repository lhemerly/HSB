#!/usr/bin/env python3
"""Cross-solver and self-refinement audits for a synthetic 1D tube pulse."""
import json
import math
import sys
from pathlib import Path
import audit_svoned_pulse
import audit_svoned_small_step_balance


def load_field(d,name,n):
    rows=[[float(v) for v in line.split()] for line in (d/f'results_pulse_seg0_{name}.dat').read_text().splitlines()]
    if len(rows)!=n+1 or any(len(row)!=21 or not all(math.isfinite(x) for x in row) for row in rows):raise ValueError('invalid native field')
    return rows


def max_native(a,b,coarse):
    p1,q1=a;p2,q2=b
    pressure=max((abs(p1[i][j]-p2[2*i][j])*.1,i,j) for i in range(coarse+1) for j in range(21))
    flow=max((abs(q1[i][j]-q2[2*i][j])*1e-6,i,j) for i in range(coarse+1) for j in range(21))
    return {'pressure_max_pa':pressure[0],'pressure_x_m':.1*pressure[1]/coarse,'pressure_time_s':.005*pressure[2],
            'flow_max_m3_s':flow[0],'flow_x_m':.1*flow[1]/coarse,'flow_time_s':.005*flow[2]}


def max_heart(a,b,coarse):
    pressure=max((abs(a[j]['cells'][i]['pressure_pa']-.5*(b[j]['cells'][2*i]['pressure_pa']+b[j]['cells'][2*i+1]['pressure_pa'])),i,j) for i in range(coarse) for j in range(21))
    flow=max((abs(a[j]['cells'][i]['flow_m3_s']-.5*(b[j]['cells'][2*i]['flow_m3_s']+b[j]['cells'][2*i+1]['flow_m3_s'])),i,j) for i in range(coarse) for j in range(21))
    return {'pressure_max_pa':pressure[0],'pressure_x_m':.1*(pressure[1]+.5)/coarse,'pressure_time_s':.005*pressure[2],
            'flow_max_m3_s':flow[0],'flow_x_m':.1*(flow[1]+.5)/coarse,'flow_time_s':.005*flow[2]}


def main(args):
    if len(args)!=10:raise SystemExit('usage: audit_svoned_pulse_space.py N50_12800 N50_25600 N100_12800 N100_25600 N200_12800 N200_25600 HEART50 HEART100 HEART200 NEW_REPORT')
    paths=list(map(Path,args)); out=paths[-1]
    heart={n:paths[6+i] for i,n in enumerate((50,100,200))}
    native={(n,steps):paths[2*i+j] for i,n in enumerate((50,100,200)) for j,steps in enumerate((12800,25600))}
    pulse={};balance={}; fields={};all_checks={}
    for n in (50,100,200):
        for steps in (12800,25600):
            key=f'{n}-{steps}';d=native[n,steps]
            p=audit_svoned_pulse.audit(d,heart[n],n,steps);pulse[key]=p
            for name,value in p['checks'].items():all_checks[f'pulse-{key}-{name}']=value
            basic={k:v for k,v in p['checks'].items() if k not in ('pressure_profile','flow_profile')}
            if not all(basic.values()):raise ValueError(f'invalid upstream control {key}')
            b=audit_svoned_small_step_balance.balance(d,heart[n],steps,n,require_profile=False);balance[key]=b
            for name,value in b['checks'].items():all_checks[f'balance-{key}-{name}']=value
            fields[n,steps]=(load_field(d,'pressure',n),load_field(d,'flow',n))
    temporal={}
    for n in (50,100,200):
        p1,q1=fields[n,12800];p2,q2=fields[n,25600]
        p=max((abs(p1[i][j]-p2[i][j])*.1,i,j) for i in range(n+1) for j in range(21))
        q=max((abs(q1[i][j]-q2[i][j])*1e-6,i,j) for i in range(n+1) for j in range(21))
        temporal[str(n)]={'pressure_max_pa':p[0],'pressure_x_m':.1*p[1]/n,'pressure_time_s':.005*p[2], 'flow_max_m3_s':q[0],'flow_x_m':.1*q[1]/n,'flow_time_s':.005*q[2]}
        all_checks[f'native-temporal-{n}']=p[0]<.1
    hs={n:json.loads(heart[n].read_text())['samples'] for n in (50,100,200)}
    spatial={'native_50_100':max_native(fields[50,25600],fields[100,25600],50),
             'native_100_200':max_native(fields[100,25600],fields[200,25600],100),
             'heart_50_100':max_heart(hs[50],hs[100],50), 'heart_100_200':max_heart(hs[100],hs[200],100)}
    for solver in ('native','heart'):
        fine=spatial[f'{solver}_100_200'];coarse=spatial[f'{solver}_50_100']
        all_checks[f'{solver}-spatial-fine-pressure']=fine['pressure_max_pa']<.1
        all_checks[f'{solver}-spatial-fine-flow']=fine['flow_max_m3_s']<1.25e-8
        fine['pressure_less_than_coarse']=fine['pressure_max_pa']<coarse['pressure_max_pa']
        fine['flow_less_than_coarse']=fine['flow_max_m3_s']<coarse['flow_max_m3_s']
    result={'checks':all_checks,'pulse':pulse,'balance':balance,'native_temporal':temporal,'spatial':spatial}
    with out.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({'checks':all_checks,'native_temporal':temporal,'spatial':spatial},sort_keys=True))
    if not all(all_checks.values()):raise SystemExit('space/time comparison failed; report retained')

if __name__=='__main__':main(sys.argv[1:])
