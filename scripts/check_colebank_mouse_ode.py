#!/usr/bin/env python3
"""Independently integrate the two-state, finite-leak LV–aorta equations."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

T = 0.11


def integrate(case, steps):
    chamber = case['chambers'][0]['values']
    rv = case['valves']
    rc = case['boundary_conditions'][1]['bc_values']
    capacitance = case['vessels'][0]['zero_d_element_values']['C']
    def rhs(t, y):
        v, p = y
        phase = t % T
        if phase <= 0.4*T:
            activation = (1-math.cos(math.pi*phase/(0.4*T)))/2
        elif phase <= 0.7*T:
            activation = (1+math.cos(math.pi*(phase-0.4*T)/(0.3*T)))/2
        else:
            activation = 0
        plv = (chamber['Epass'] + chamber['Emax']*activation) * (v-chamber['Vrest'])
        def valve(dp, params):
            return dp / params['Rmin' if dp > 0 else 'Rmax']
        qm = valve(5-plv, rv[0]['params'])
        qa = valve(plv-p, rv[1]['params'])
        return qm-qa, (qa-(p-rc['Pd'])/rc['R'])/capacitance
    h = T/steps
    y = (80., 20./capacitance)
    samples = []
    for n in range(30*steps+1):
        t = n*h
        if n >= 29*steps and n % (steps//400) == 0:
            samples.append((t, *y))
        if n == 30*steps:
            break
        a = rhs(t,y)
        b = rhs(t+h/2,tuple(y[i]+h*a[i]/2 for i in range(2)))
        c = rhs(t+h/2,tuple(y[i]+h*b[i]/2 for i in range(2)))
        d = rhs(t+h,tuple(y[i]+h*c[i] for i in range(2)))
        y = tuple(y[i]+h*(a[i]+2*b[i]+2*c[i]+d[i])/6 for i in range(2))
    return samples


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', type=Path)
    p.add_argument('run', type=Path)
    p.add_argument('result', type=Path)
    args = p.parse_args()
    if args.result.exists():
        raise ValueError('result must not exist')
    case = json.loads(args.case.read_text())
    execution = json.loads((args.run / 'execution.json').read_text())
    if hashlib.sha256(args.case.read_bytes()).hexdigest() != execution['case_sha256'] or hashlib.sha256((args.run / 'output.csv').read_bytes()).hexdigest() != execution['result']['csv_sha256'] or execution['exit_code'] != 0:
        raise ValueError('run identity mismatch')
    coarse, fine = integrate(case, 4000), integrate(case, 8000)
    streams = {key: [] for key in ('pressure:aortic:aorta','Vc:left_ventricle')}
    with (args.run / 'output.csv').open(newline='') as f:
        for row in csv.DictReader(f):
            if row['name'] in streams and float(row['time']) >= 29*T-1e-10:
                streams[row['name']].append((float(row['time']),float(row['y'])))
    if len(coarse)!=401 or len(fine)!=401 or any(len(v)!=401 for v in streams.values()):
        raise ValueError('unexpected final-cycle sample count')
    metrics = {}
    for index, (label, field) in enumerate([('volume_uL','Vc:left_ventricle'),('aortic_pressure_mmHg','pressure:aortic:aorta')], start=1):
        solver = streams[field]
        if max(abs(a[0]-b[0]) for a,b in zip(fine,solver)) > 1e-8:
            raise ValueError('different sample times')
        metrics[label] = {'rk4_4000_vs_8000_max_abs': max(abs(a[index]-b[index]) for a,b in zip(coarse,fine)), 'svzerod_400_vs_rk4_8000_max_abs': max(abs(a[index]-b[1]) for a,b in zip(fine,solver))}
    args.result.write_text(json.dumps({'status':'computed', 'scope':'numerical comparison for one finite-leak synthetic model; no accuracy threshold or clinical validation', 'metrics':metrics},indent=2)+'\n')


if __name__=='__main__':
    main()
