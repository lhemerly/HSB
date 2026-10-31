#!/usr/bin/env python3
"""Endpoint-quadrature conservation audit for a synthetic single-vessel RCR case."""
import json
import math
import sys
from pathlib import Path
import audit_svoned_pulse


def balance(directory, heart, steps, cells=200, require_profile=True):
    if cells not in (50, 100, 200, 400, 800): raise ValueError("unsupported cell count")
    pre=audit_svoned_pulse.audit(directory,heart,cells,steps)
    required = {k:v for k,v in pre['checks'].items() if require_profile or k not in ('pressure_profile', 'flow_profile')}
    if not all(required.values()):
        raise ValueError('native/Heart profile precheck failed')
    def field(name):
        return [[float(x) for x in line.split()] for line in (directory/f'results_pulse_seg0_{name}.dat').read_text().splitlines()]
    a,p,q=field('area'),field('pressure'),field('flow')
    n=cells;dx=10./n;dt=.005; compliance=.001;rp=rd=50.
    volume=[dx*(.5*a[0][j]+sum(a[i][j] for i in range(1,n))+.5*a[n][j]) for j in range(21)]
    pc=[p[n][j]-rp*q[n][j] for j in range(21)]
    storage=[volume[j]+compliance*pc[j] for j in range(21)]
    inlet=[q[0][j] for j in range(21)]
    distal=[pc[j]/rd for j in range(21)]
    cumulative=0.; cumulative_in=0.; windows=[]
    for j in range(1,21):
        inflow=.5*dt*(inlet[j-1]+inlet[j]);outflow=.5*dt*(distal[j-1]+distal[j]);
        residual=storage[j]-storage[j-1]-inflow+outflow
        cumulative+=residual;cumulative_in+=inflow
        windows.append({'time_s':j*dt,'vessel_volume_cm3':volume[j],'capacitor_pressure_dyn_cm2':pc[j],'distal_flow_cm3_s':distal[j],'interval_inlet_cm3':inflow,'interval_distal_cm3':outflow,'interval_residual_cm3':residual,'cumulative_residual_cm3':cumulative})
    max_interval=max(abs(x['interval_residual_cm3']) for x in windows)
    max_cumulative=max(abs(x['cumulative_residual_cm3']) for x in windows)
    if not all(math.isfinite(x) for x in [max_interval,max_cumulative,cumulative_in]):raise ValueError('non-finite balance')
    checks={'window':max_interval<1e-4,'cumulative':max_cumulative<5e-4,'input_volume':abs(cumulative_in-.025)<1e-12}
    return {'checks':checks,'steps':steps,'max_interval_residual_cm3':max_interval,'max_cumulative_residual_cm3':max_cumulative,'inlet_volume_cm3':cumulative_in,'windows':windows}

if __name__=='__main__':
    if len(sys.argv) not in (5,6): raise SystemExit('usage: audit_svoned_small_step_balance.py NATIVE_DIR HEART_JSON STEPS NEW_REPORT [CELLS]')
    result=balance(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[3]),int(sys.argv[5]) if len(sys.argv)==6 else 200)
    with Path(sys.argv[4]).open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result,sort_keys=True))
    if not all(result['checks'].values()):raise SystemExit('endpoint balance failed; report retained')
