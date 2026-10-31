#!/usr/bin/env python3
"""Compare prior transient fixtures after adding a steady Stokes path."""
import json
import sys
from pathlib import Path
import numpy as np


def difference(a,b):
    a=np.asarray(a,dtype=float);b=np.asarray(b,dtype=float)
    if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():raise ValueError('invalid regression data')
    return float(np.max(np.abs(a-b)))


def main():
    old_duct,new_duct,old_cardiac,new_cardiac,output=map(Path,sys.argv[1:6])
    old,new,oldc,newc=[json.loads(p.read_text()) for p in (old_duct,new_duct,old_cardiac,new_cardiac)]
    if old['schema']!=new['schema'] or old['n']!=new['n'] or old['dt']!=new['dt'] or new.get('steady'):
        raise ValueError('transient duct mismatch')
    duct={k:difference(old[k],new[k]) for k in ('velocity','pressure','initial_velocity')}
    fields=('fluid_velocity_m_s','fluid_pressure_pa','solid_displacement_m','solid_velocity_m_s','circuit_pressures_pa','circuit_volumes_m3')
    if oldc['topology']!=newc['topology'] or len(oldc['steps'])!=len(newc['steps']):raise ValueError('cardiac topology mismatch')
    cardiac={k:difference(oldc['final'][k],newc['final'][k]) for k in fields}
    if max(duct.values())>1e-10 or max(cardiac.values())>1e-10:
        raise ValueError('transient regression exceeds bound')
    output.write_text(json.dumps({'scope':'previous synthetic transient fixtures; not a general solver equivalence test',
        'duct_max_abs':duct,'cardiac_final_max_abs':cardiac,'checks_passed':True},indent=2)+'\n')


if __name__=='__main__':main()
