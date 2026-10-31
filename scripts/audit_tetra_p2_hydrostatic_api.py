#!/usr/bin/env python3
"""Compare public hydrostatic API replays to the archived example prototype."""
import json
import sys
from pathlib import Path
import numpy as np


def maximum_difference(a, b):
    a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float)
    if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError('mismatched or nonfinite replay data')
    return float(np.max(np.abs(a-b)))


def main():
    reference,new,output=map(Path,sys.argv[1:4]);results=[]
    fields={'fluid_velocity_m_s':1e-10,'fluid_pressure_pa':1e-8,
            'solid_displacement_m':1e-15,'solid_velocity_m_s':1e-10,
            'circuit_pressures_pa':1e-8,'circuit_volumes_m3':1e-15}
    initial={'vertices':1e-15,'pressure':1e-8,'momentum_residual_n':1e-15,
             'solid_force_n':1e-15,'initial_solid_displacement_m':1e-15,
             'circuit_volumes_m3':1e-15}
    for n in (10,20,40,80):
        old=json.loads((reference/f'case-{n}.json').read_text())
        now=json.loads((new/f'case-{n}.json').read_text())
        if old['topology']!=now['topology'] or len(now['steps'])!=n or abs(now['final']['time_s']-0.001)>1e-13:
            raise ValueError('topology or duration mismatch')
        d0={k:maximum_difference(old['initial'][k],now['initial'][k]) for k in initial}
        d1={k:maximum_difference(old['final'][k],now['final'][k]) for k in fields}
        if any(d0[k]>bound for k,bound in initial.items()) or any(d1[k]>bound for k,bound in fields.items()):
            raise ValueError(f'prototype replay exceeded tolerance for {n} steps: {d0}, {d1}')
        results.append({'steps':n,'initial_max_abs':d0,'final_max_abs':d1})
    output.write_text(json.dumps({'reference':'example-specific hydrostatic initializer','scope':'same synthetic inputs; numerical replay comparison, not an independent physical accuracy test','checks_passed':True,'results':results},indent=2)+'\n')


if __name__=='__main__':main()
