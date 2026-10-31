#!/usr/bin/env python3
"""Compare the volume-balanced synthetic circuit to the prior nonlinear case."""
import json
import sys
from pathlib import Path
import numpy as np


def metrics(a,b):
    a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float)
    if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError('invalid comparison field')
    return float(np.max(np.abs(a-b)))


def main():
    prior,current,output=map(Path,sys.argv[1:4]);cases=[]
    steps=tuple(int(n) for n in sys.argv[4:]) if len(sys.argv)>4 else (10,20,40,80)
    if not steps or len(set(steps))!=len(steps) or any(n not in (10,20,40,80) for n in steps):raise ValueError('invalid comparison steps')
    for n in steps:
        a=json.loads((current/f'case-{n}.json').read_text());b=json.loads((prior/f'case-{n}.json').read_text())
        if a['topology']['mode']!='replacement-balanced' or b['topology']['mode']!='replacement-nonlinear' or len(a['steps'])!=n or len(b['steps'])!=n:
            raise ValueError('incorrect comparison cases')
        if abs(a['final']['time_s']-b['final']['time_s'])>1e-13:raise ValueError('comparison durations differ')
        if {k:v for k,v in a['topology'].items() if k!='mode'}!={k:v for k,v in b['topology'].items() if k!='mode'}:
            raise ValueError('topology differs')
        before=a['initial']['initial_volume_balance']['prebalance_circuit_volumes_m3']
        if not np.array_equal(np.asarray(before),np.asarray(b['initial']['circuit_volumes_m3'])):
            raise ValueError('prebalance 0D state differs')
        initial={k:metrics(a['initial'][k],b['initial'][k]) for k in ('vertices','velocity','pressure','initial_solid_displacement_m')}
        if initial['vertices']>1e-15 or initial['velocity']>1e-10 or initial['pressure']>1e-8 or initial['initial_solid_displacement_m']>1e-15:
            raise ValueError('initial 3D state changed during volume allocation')
        for i in (5,6):
            if a['initial']['circuit_pressure_pa'][i]!=b['initial']['circuit_pressure_pa'][i]:raise ValueError('port pressure changed')
        fields=('fluid_velocity_m_s','fluid_pressure_pa','solid_displacement_m','solid_velocity_m_s','circuit_pressures_pa','circuit_volumes_m3')
        final={k:metrics(a['final'][k],b['final'][k]) for k in fields}
        cases.append({'steps':n,'initial_max_abs':initial,'final_max_abs':final})
    output.write_text(json.dumps({'scope':'same synthetic initial fluid state with donor volume adjusted; final differences include the resulting circuit changes, not an accuracy estimate','checks_passed':True,'cases':cases},indent=2)+'\n')


if __name__=='__main__':main()
