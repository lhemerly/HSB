#!/usr/bin/env python3
"""Independently reassemble endpoint equations from the external CSV output.

Post-hoc diagnostic only; this does not revise the comparison's prior gates.
"""
import argparse
import collections
import csv
import hashlib
import json
import math
from pathlib import Path

CHAMBER_PRESSURES={'right_atrium':'pressure:right_atrium:tricuspid',
    'right_ventricle':'pressure:right_ventricle:pulmonary',
    'left_atrium':'pressure:left_atrium:mitral','left_ventricle':'pressure:left_ventricle:aortic'}
VALVE_FIELDS={'tricuspid':('pressure:right_atrium:tricuspid','pressure:tricuspid:right_ventricle','flow:right_atrium:tricuspid'),
    'pulmonary':('pressure:right_ventricle:pulmonary','pressure:pulmonary:pul_artery','flow:right_ventricle:pulmonary'),
    'mitral':('pressure:left_atrium:mitral','pressure:mitral:left_ventricle','flow:left_atrium:mitral'),
    'aortic':('pressure:left_ventricle:aortic','pressure:aortic:sys_artery','flow:left_ventricle:aortic')}
PRESSURE_GROUPS=(('pressure:J1:right_atrium','pressure:right_atrium:tricuspid'),
    ('pressure:tricuspid:right_ventricle','pressure:right_ventricle:pulmonary'),
    ('pressure:J3:left_atrium','pressure:left_atrium:mitral','pressure:pul_vein1:J3','pressure:pul_vein2:J3'),
    ('pressure:mitral:left_ventricle','pressure:left_ventricle:aortic'),
    ('pressure:pulmonary:pul_artery','pressure:pul_artery:J0','pressure:J0:Rpul_artery','pressure:J0:Lpul_artery'),
    ('pressure:Rpul_artery:J0a','pressure:J0a:pul_vein1'),
    ('pressure:Lpul_artery:J0b','pressure:J0b:pul_vein2'),
    ('pressure:sys_artery:J2','pressure:J2:sys_vein'),('pressure:sys_vein:J1','pressure:J1:right_atrium'))


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def chamber_pressure(t,period,chamber,volume):
    a=chamber['activation_function'];v=chamber['values']
    if chamber['type']!='LinearElastanceChamber' or a['type']!='piecewise_cosine':raise ValueError('unsupported law')
    tc=math.fmod(t-a['contract_start'],period);tr=math.fmod(t-a['relax_start'],period)
    if 0<=tc<a['contract_duration']:activation=(1-math.cos(math.pi*tc/a['contract_duration']))/2
    elif 0<=tr<a['relax_duration']:activation=(1+math.cos(math.pi*tr/a['relax_duration']))/2
    else:activation=0.
    return (v['Epass']+v['Emax']*activation)*(volume-v['Vrest'])


def valve_residual(up,down,flow,valve):
    p=valve['params'];r=p['Rmin'] if down<up else p['Rmax']
    return up-down-r*flow


def read_groups(path,period,intervals):
    if path.stat().st_size>96*1024*1024:raise ValueError('output size limit')
    csv.field_size_limit(4096);groups=collections.defaultdict(list)
    with path.open(newline='') as stream:
        reader=csv.DictReader(stream)
        if reader.fieldnames!=['name','time','y']:raise ValueError('header')
        for row in reader:
            if None in row or any(v is None for v in row.values()):raise ValueError('row')
            time,value=float(row['time']),float(row['y'])
            if not math.isfinite(time) or not math.isfinite(value):raise ValueError('nonfinite')
            groups[row['name']].append((time,value))
    if len(groups)!=48:raise ValueError('variable count')
    for values in groups.values():
        if len(values)!=3*intervals+1 or any(abs(t-i*period/intervals)>1e-9 for i,(t,_) in enumerate(values)):
            raise ValueError('sample count or time')
    return groups


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('external_config',type=Path);p.add_argument('external_csv',type=Path);p.add_argument('new_output',type=Path)
    args=p.parse_args()
    if args.new_output.exists():raise SystemExit('refusing to overwrite')
    cfg=json.loads(args.external_config.read_text());s=cfg['simulation_parameters']
    if s['rho_infty']!=0. or s['steady_initial'] is not False or s['number_of_cardiac_cycles']!=3:
        raise SystemExit('unexpected comparison configuration')
    period=s['cardiac_period'];intervals=s['number_of_time_pts_per_cardiac_cycle']-1
    groups=read_groups(args.external_csv,period,intervals)
    chambers={c['name']:c for c in cfg['chambers']};valves={v['name']:v for v in cfg['valves']}
    chamber_max={name:0. for name in CHAMBER_PRESSURES};valve_max={name:0. for name in VALVE_FIELDS}
    pressure_scale=1.;junction_residual=0.;initial_error=0.
    for name,value in cfg['initial_condition'].items():
        initial_error=max(initial_error,abs(groups[name][0][1]-value))
    for i in range(3*intervals+1):
        t=i*period/intervals
        get=lambda key:groups[key][i][1]
        for name,key in CHAMBER_PRESSURES.items():
            actual=get(key);expected=chamber_pressure(t,period,chambers[name],get('Vc:'+name))
            chamber_max[name]=max(chamber_max[name],abs(actual-expected));pressure_scale=max(pressure_scale,abs(actual),abs(expected))
        for name,(a,b,q) in VALVE_FIELDS.items():
            up,down,flow=get(a),get(b),get(q)
            valve_max[name]=max(valve_max[name],abs(valve_residual(up,down,flow,valves[name])))
            pressure_scale=max(pressure_scale,abs(up),abs(down))
        for group in PRESSURE_GROUPS:
            first=get(group[0]);junction_residual=max(junction_residual,*(abs(get(key)-first) for key in group[1:]))
    result={'schema':'heart-svzerod-four-chamber-endpoint-diagnostic-v1',
        'scope':'post-hoc external endpoint equation diagnostic; not a preregistered gate or clinical validation',
        'external_config_sha256':sha(args.external_config),'external_csv_sha256':sha(args.external_csv),
        'script_sha256':sha(Path(__file__)),'intervals_per_cycle':intervals,'samples':3*intervals+1,
        'initial_absolute_difference':initial_error,'pressure_scale':pressure_scale,
        'chamber_max_abs_residual':chamber_max,'valve_max_abs_residual':valve_max,
        'junction_pressure_max_abs_residual':junction_residual,
        'max_normalized_residual':max(*chamber_max.values(),*valve_max.values(),junction_residual)/pressure_scale}
    with args.new_output.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({'max_normalized_residual':result['max_normalized_residual'],
                      'initial_absolute_difference':initial_error},sort_keys=True))


if __name__=='__main__':main()
