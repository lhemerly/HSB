#!/usr/bin/env python3
"""Compare matched synthetic Newton and Picard endpoints; differences are not exact errors."""
import json
import sys
from pathlib import Path
import numpy as np


def audit(newton_path, picard_path):
    newton=json.loads(newton_path.read_text());picard=json.loads(picard_path.read_text())
    if newton['nonlinear_solver']['method'] not in ('newton','newton-line-search') or picard['topology']!=newton['topology']:
        raise ValueError('incompatible solver cases')
    if len(newton['steps'])!=len(picard['steps']) or abs(newton['final']['time_s']-picard['final']['time_s'])>1e-14:
        raise ValueError('time grids differ')
    grid_difference=max(abs(a['time_s']-b['time_s']) for a,b in zip(newton['steps'],picard['steps']))
    if grid_difference>1e-14:raise ValueError('time grids differ')
    for name in ('vertices','cells','cell_nodes','velocity','pressure','initial_solid_displacement_m','circuit_volumes_m3','circuit_pressure_pa'):
        if not np.array_equal(np.asarray(newton['initial'][name]),np.asarray(picard['initial'][name])):
            raise ValueError('initial state differs: '+name)
    differences={}
    for name in ('fluid_velocity_m_s','fluid_pressure_pa','solid_displacement_m','solid_velocity_m_s','circuit_pressures_pa'):
        a=np.asarray(newton['final'][name],dtype=float);b=np.asarray(picard['final'][name],dtype=float)
        if a.shape!=b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
            raise ValueError('invalid endpoint: '+name)
        differences[name]=float(np.max(np.abs(a-b)))
    rows=newton['steps'];limits=newton['limits']
    if any(row['maximum_pressure_residual_pa']>limits['pressure_tolerance_pa'] or abs(row['cumulative_volume_change_m3'])>limits['cumulative_volume_tolerance_m3'] for row in rows):
        raise ValueError('coupling limits exceeded')
    if any(row['fsi_evaluations']-row['network_evaluations']!=row['pressure_nonlinear_backtracks'] for row in rows):
        raise ValueError('pressure trial work accounting mismatch')
    return {'steps':len(rows),'duration_s':newton['final']['time_s'],'initial_state_matches':True,'maximum_time_grid_difference_s':grid_difference,
            'endpoint_max_absolute_differences':differences,
            'maximum_pressure_residual_pa':max(row['maximum_pressure_residual_pa'] for row in rows),
            'maximum_cumulative_volume_change_m3':max(abs(row['cumulative_volume_change_m3']) for row in rows),
            'newton_solve_range':[min(row['nonlinear_solves'] for row in rows),max(row['nonlinear_solves'] for row in rows)],
            'pressure_nonlinear_backtracks':sum(row['pressure_nonlinear_backtracks'] for row in rows),
            'scope':'matched synthetic 1 mm moving-mesh startup; differences are not exact errors or clinical validation',
            'checks_passed':True}


if __name__=='__main__':
    a,b,out=map(Path,sys.argv[1:4]); result=audit(a,b)
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result,allow_nan=False))
