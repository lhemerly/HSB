#!/usr/bin/env python3
"""Informed CFL and mesh sensitivity audit for one synthetic tube pulse."""
import json
import sys
from pathlib import Path
import audit_svoned_pulse
from audit_svoned_pulse_space import max_heart


def same_grid(a,b,n):
    pressure=max((abs(a[j]['cells'][i]['pressure_pa']-b[j]['cells'][i]['pressure_pa']),i,j) for i in range(n) for j in range(21))
    flow=max((abs(a[j]['cells'][i]['flow_m3_s']-b[j]['cells'][i]['flow_m3_s']),i,j) for i in range(n) for j in range(21))
    return {'pressure_max_pa':pressure[0],'pressure_x_m':.1*(pressure[1]+.5)/n,'pressure_time_s':.005*pressure[2],
            'flow_max_m3_s':flow[0],'flow_x_m':.1*(flow[1]+.5)/n,'flow_time_s':.005*flow[2]}


def main(args):
    if len(args)!=15:raise SystemExit('usage: audit_svoned_pulse_heart_cfl.py N100 N200 N400 H100_05 H200_05 H400_05 H100_025 H200_025 H400_025 H100_0125 H200_0125 H400_0125 PRIOR_SPACE PRIOR400 NEW_REPORT')
    p=list(map(Path,args));natives={n:p[i] for i,n in enumerate((100,200,400))};hearts={(n,cfl):p[3+3*i+j] for i,cfl in enumerate((0.5,0.25,0.125)) for j,n in enumerate((100,200,400))};prior=json.loads(p[12].read_text());prior400=json.loads(p[13].read_text());pulse={};data={};checks={};steps={}
    for n in (100,200,400):
        for cfl in (0.5,0.25,0.125):
            key=f'{n}-{cfl}';record=json.loads(hearts[n,cfl].read_text())
            if record.get('spatial_scheme','maccormack')!='maccormack' or (cfl==0.5 and 'cfl_limit' in record) or (cfl!=0.5 and record.get('cfl_limit')!=cfl):raise ValueError(f'bad scheme/CFL label {key}')
            a=audit_svoned_pulse.audit(natives[n],hearts[n,cfl],n,25600);pulse[key]=a
            for k,v in a['checks'].items():checks[f'pulse-{key}-{k}']=v
            if not all(v for k,v in a['checks'].items() if k not in ('pressure_profile','flow_profile')):raise ValueError(f'invalid trajectory {key}')
            data[n,cfl]=record['samples'];steps[key]=record['accepted_steps']
    temporal={}
    for n in (100,200,400):
        for a,b in ((0.5,0.25),(0.25,0.125)):
            key=f'{n}-{a}-{b}';r=same_grid(data[n,a],data[n,b],n);temporal[key]=r
            checks[f'time-{key}-pressure']=r['pressure_max_pa']<.05;checks[f'time-{key}-flow']=r['flow_max_m3_s']<1.25e-8
        temporal[f'{n}-0.25-0.125']['pressure_less_than_coarse']=temporal[f'{n}-0.25-0.125']['pressure_max_pa']<temporal[f'{n}-0.5-0.25']['pressure_max_pa']
    old={100:prior['spatial']['heart_100_200'],200:prior400['spatial']['heart_200_400']};spatial={}
    for n in (100,200):
        r=max_heart(data[n,.125],data[2*n,.125],n);r['pressure_less_than_default_cfl']=r['pressure_max_pa']<old[n]['pressure_max_pa'];spatial[f'{n}-{2*n}']=r
        checks[f'space-{n}-{2*n}-pressure']=r['pressure_max_pa']<.1;checks[f'space-{n}-{2*n}-flow']=r['flow_max_m3_s']<1.25e-8
    result={'checks':checks,'pulse':pulse,'temporal':temporal,'spatial_cfl_0_125':spatial,'default_cfl_reference':old,'accepted_steps':steps}
    with p[14].open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({'checks':checks,'temporal':temporal,'spatial_cfl_0_125':spatial,'accepted_steps':steps},sort_keys=True))
    if not all(checks.values()):raise SystemExit('CFL/mesh sensitivity failed; report retained')

if __name__=='__main__':main(sys.argv[1:])
