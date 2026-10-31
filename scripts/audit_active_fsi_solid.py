#!/usr/bin/env python3
"""Independently reassemble solid balance and active work for an FSI trace."""
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: audit_active_fsi_solid.py TRACE_JSON REPORT_JSON')
    raw = Path(sys.argv[1]).read_bytes()
    trace = json.loads(raw)
    assert trace['schema'] == 'heart-active-fsi-solid-v1' and len(trace['states']) == 3
    x = np.asarray(trace['reference_vertices'], dtype=float)
    cells = np.asarray(trace['cells'], dtype=int)
    fibers = np.asarray(trace['reference_fibers'], dtype=float)
    assert x.shape == (8, 3) and cells.shape == (6, 4) and fibers.shape == (6, 3)
    assert np.isfinite(x).all() and np.isfinite(fibers).all()
    assert np.max(np.abs(np.sum(fibers*fibers, axis=1)-1.)) < 1e-12
    fixed = np.zeros_like(x, dtype=bool)
    for i, axis in trace['fixed_dofs']:
        assert not fixed[i, axis]
        fixed[i, axis] = True
    mu = trace['young_pa'] / (2 * (1 + trace['poisson']))
    bulk = trace['young_pa'] / (3 * (1 - 2 * trace['poisson']))
    density = trace['density_kg_m3']
    mass = np.zeros(len(x))
    geometry = []
    for cell in cells:
        points = x[cell]
        gradients = np.linalg.inv(np.column_stack((np.ones(4), points)))[1:, :].T
        volume = abs(float(np.linalg.det((points[1:] - points[0]).T))) / 6
        assert volume > 0 and np.isfinite(volume)
        geometry.append((cell, gradients, volume))
        mass[cell] += density * volume / 4
    mass_error = float(np.max(np.abs(mass - np.asarray(trace['lumped_mass_kg']))))
    assert mass_error < 1e-11
    old = None
    results = []
    for index, state in enumerate(trace['states']):
        u = np.asarray(state['displacement_m']); velocity = np.asarray(state['velocity_m_s'])
        acceleration = np.asarray(state['acceleration_m_s2']); load = np.asarray(state['force_n'])
        tension = np.asarray(state['tension_pa'])
        assert all(a.shape == x.shape and np.isfinite(a).all() for a in (u, velocity, acceleration, load))
        assert tension.shape == (len(cells),) and np.isfinite(tension).all() and np.all(tension >= 0)
        passive_force = np.zeros_like(x); active_force = np.zeros_like(x)
        for c, (cell, gradients, volume) in enumerate(geometry):
            f = np.eye(3) + u[cell].T @ gradients
            j = float(np.linalg.det(f)); assert j > 0 and math.isfinite(j)
            inverse_transpose = np.linalg.inv(f).T
            invariant = float(np.sum(f*f))
            passive_stress = mu*j**(-2/3)*(f-invariant*inverse_transpose/3) + bulk*(j-1)*inverse_transpose
            active_stress = tension[c] * np.outer(f @ fibers[c], fibers[c])
            for local, node in enumerate(cell):
                passive_force[node] += volume * (passive_stress @ gradients[local])
                active_force[node] += volume * (active_stress @ gradients[local])
        force_error = float(np.max(np.abs(active_force - np.asarray(state['active_force_n']))))
        residual = float(np.max(np.abs((mass[:, None]*acceleration + passive_force + active_force - load)[~fixed])))
        assert force_error < 1e-12 and residual < 1e-9
        kinetic = 0.5 * float(np.sum(mass[:, None]*velocity*velocity))
        assert abs(kinetic-state['kinetic_energy_j']) < 1e-12
        result = {'time_s': state['time_s'], 'max_active_force_error_n': force_error,
                  'max_free_solid_balance_n': residual}
        if old is not None:
            dt = trace['dt_s']; assert abs(state['time_s']-old['time']-dt) < 1e-14
            u_expected = old['u'] + dt*old['velocity'] + 0.25*dt*dt*(old['acceleration']+acceleration)
            v_expected = old['velocity'] + 0.5*dt*(old['acceleration']+acceleration)
            u_error = float(np.max(np.abs(u-u_expected))); v_error = float(np.max(np.abs(velocity-v_expected)))
            active_work = -0.5*float(np.sum((old['active_force']+active_force)*(u-old['u'])))
            work_error = abs(active_work-state['active_work_j'])
            work_limit = 1e-24 + 1e-12 * max(abs(active_work), abs(state['active_work_j']))
            assert u_error < 1e-15 and v_error < 1e-12 and work_error < work_limit
            result.update({'newmark_displacement_error_m':u_error,'newmark_velocity_error_m_s':v_error,
                           'active_work_j':active_work,'active_work_error_j':work_error,'active_work_error_limit_j':work_limit})
        else:
            assert state['time_s'] == 0 and state['active_work_j'] is None
        old = {'time':state['time_s'],'u':u,'velocity':velocity,'acceleration':acceleration,'active_force':active_force}
        results.append(result)
    report = {'trace_sha256':hashlib.sha256(raw).hexdigest(),'checks_passed':True,
              'mass_error_kg':mass_error,'states':results,
              'scope':'Independent finite-strain solid and active-force/work reassembly for two FSI steps; does not independently audit fluid, interface, refinement, physiology or clinical accuracy.'}
    with Path(sys.argv[2]).open('x') as out:
        json.dump(report,out,indent=2,sort_keys=True,allow_nan=False);out.write('\n')
    print('independent active FSI solid and work audit passed')


if __name__ == '__main__':
    main()
