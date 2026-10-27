#!/usr/bin/env python3
"""Exploratory Taylor-Green solver test of periodic continuity initialization."""
import argparse
import json
import shutil
import time
from pathlib import Path

import numpy as np
import benchmark_beltrami_flow as beltrami
import benchmark_centered_vulkan as f64runner
import benchmark_direct_flow as common
import benchmark_voxel_adapter as voxel
import benchmark_voxel_taylor as taylor
import check_periodic_continuity_initializer as formula

OLD = Path('data/direct-flow-validation/voxel-taylor-v1')
PLAN = Path('docs/periodic-continuity-solver-plan.md')
CASES = ((8, 23), (16, 91), (32, 363))


def correction(n, steps):
    # These are the archived Taylor-Green physical parameters, with no fitting.
    formula.A = taylor.A
    grid = formula.Periodic(n)
    u = formula.fields(n, 'taylor_green')
    jac = grid.jacobian(u)
    p, _ = grid.pressure(u)
    acc = (-np.einsum('...j,...ij->...i', u, jac) - grid.gradient(p)/formula.RHO
           + formula.NU*np.stack([grid.laplacian(u[..., i]) for i in range(3)], axis=-1))
    pt_source = -2*formula.RHO*np.einsum('...ij,...ji->...', jac, grid.jacobian(acc))
    pt = grid.poisson(pt_source)
    h, dt = formula.L/n, taylor.T/steps
    cs2 = (h/dt)**2/3
    rho = 1+p/(formula.RHO*cs2)
    source = -pt/(formula.RHO*cs2) - grid.divergence(rho[..., None]*u)
    delta = grid.gradient(grid.poisson(source))/rho[..., None]
    return rho, delta


def main(root):
    start = time.monotonic()
    root.mkdir(parents=True, exist_ok=False)
    old = json.loads((OLD/'results.json').read_text())
    contract = json.loads((OLD/'contract.json').read_text())
    assert common.sha(OLD/'contract.json') == old['contract_sha256']
    assert old['completed'] and old['variant_passed']['equilibrium']
    for kind in ('voxel', 'f64'):
        assert common.sha(OLD/(kind+'-executable')) == contract['binary_sha256'][kind]
    for n, steps in CASES:
        seed = OLD/f'equilibrium/seed-{n}-{steps}/initial.f32'
        assert common.sha(seed) == old['seeds'][f'equilibrium-{n}-{steps}']['sha256']
    paths = [PLAN, Path('docs/periodic-continuity-initializer-plan.md'),
             Path('scripts/check_periodic_continuity_initializer.py'), Path(__file__).resolve().relative_to(Path.cwd().resolve()),
             Path('scripts/benchmark_voxel_taylor.py'), Path('scripts/benchmark_voxel_adapter.py'),
             Path('scripts/benchmark_centered_vulkan.py'), Path('scripts/benchmark_direct_flow.py'),
             Path('scripts/benchmark_beltrami_flow.py')]
    hashes = {str(p): common.sha(p) for p in paths}
    for p in paths:
        dst = root/'sources'/p
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(p, dst)
    binaries = {}
    for kind in ('voxel', 'f64'):
        binaries[kind] = root/(kind+'-executable')
        shutil.copy2(OLD/(kind+'-executable'), binaries[kind])
    common.save(root/'contract.json', {'schema': 'periodic-continuity-solver-contract-v1',
       'source_sha256': hashes, 'old_results_sha256': common.sha(OLD/'results.json'),
       'old_contract_sha256': common.sha(OLD/'contract.json'), 'binary_sha256': contract['binary_sha256'],
       'cases': CASES, 'same_data_exploratory': True})
    card = common.card_counters()
    runs, metrics, seeds, parity = [], {}, {}, {}
    for n, steps in CASES:
        base = np.fromfile(OLD/f'equilibrium/seed-{n}-{steps}/initial.f32', dtype='<f4').reshape(n,n,n,19)
        rho, delta = correction(n, steps)
        scale = (taylor.T/steps)/(taylor.H/n)
        increment = 3*voxel.W*rho[...,None]*scale*np.einsum('qa,...a->...q', voxel.C, delta)
        candidate = (base.astype('f8') + increment).astype('<f4')
        assert np.isfinite(candidate).all() and np.min(candidate)>0
        seed = root/f'initial-{n}-{steps}.f32'
        candidate.tofile(seed)
        seeds[str(n)] = {'sha256': common.sha(seed), 'max_correction_m_s': float(np.max(np.linalg.norm(delta,axis=-1))),
                         'max_actual_mass_change': float(np.max(np.abs(np.sum(candidate.astype('f8')-base.astype('f8'),axis=-1)))),
                         'min_population': float(np.min(candidate))}
        local = {}
        for kind in ('f64', 'cpu', 'vulkan'):
            if kind == 'f64':
                row = f64runner.execute(root, binaries['f64'], f'taylor-{n}-{steps}-f64', seed, n, steps, steps, taylor.T, kind, card, start)
            else:
                row = voxel.execute(root, binaries['voxel'], 'taylor', seed, n, steps, kind, card, start)
            runs.append(row); local[kind] = row
        if any(row['status'] != 'completed' or not row['resource_passed'] for row in local.values()):
            continue
        vref, pref = taylor.exact(n, taylor.T)
        velocity, pressure = {}, {}
        for kind, row in local.items():
            folder = root/row['name']
            density = np.fromfile(folder/'density.f64',dtype='<f8').reshape(n,n,n)
            velocity[kind] = np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            populations = np.fromfile(folder/'trial.f64',dtype='<f8')
            pressure[kind] = (taylor.H/n/(taylor.T/steps))**2/3*(density-density.mean())
            d = row['report'] if kind == 'f64' else row['report']['diagnostics']
            finite = bool(np.isfinite(populations).all() and np.isfinite(velocity[kind]).all()
                          and np.isfinite(density).all() and np.all(density>0))
            metrics[f'{kind}-{n}'] = {'finite_positive': finite, 'maximum_mach': d['maximum_mach'],
                'relative_mass_drift': d['relative_mass_drift'],
                'velocity_relative_l2': float(np.linalg.norm(velocity[kind]-vref)/np.linalg.norm(vref)),
                'pressure_relative_l2': float(np.linalg.norm(pressure[kind]-pref)/np.linalg.norm(pref)),
                'normalized_discrete_divergence': beltrami.divergence(velocity[kind])}
        parity[str(n)] = {'same_input': len({r['initial_sha256'] for r in local.values()})==1,
             'velocity_relative_l2': float(np.linalg.norm(velocity['cpu']-velocity['vulkan'])/np.linalg.norm(vref)),
             'velocity_maximum_m_s': float(np.max(np.abs(velocity['cpu']-velocity['vulkan']))),
             'pressure_relative_l2': float(np.linalg.norm(pressure['cpu']-pressure['vulkan'])/np.linalg.norm(pref))}
    complete = len(metrics)==9 and len(runs)==9
    gates, comparison = {}, {}
    for kind in ('f64','cpu','vulkan'):
        if not complete:
            gates[kind] = False
            continue
        m = [metrics[f'{kind}-{n}'] for n, _ in CASES]
        v = [x['velocity_relative_l2'] for x in m]
        p = [x['pressure_relative_l2'] for x in m]
        control = old['refinement'][f'equilibrium-{kind}']['pressure_errors']
        specialized = old['refinement'][f'continuity-{kind}']['pressure_errors']
        checks = {'finite_mass_mach': all(x['finite_positive'] and x['maximum_mach']<=.15 and x['relative_mass_drift']<=.002 for x in m),
                  'velocity_refinement': v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25,
                  'pressure_refinement': p[0]>p[1]>p[2],
                  'fine_accuracy': v[2]<=.05 and p[2]<=.20 and m[2]['normalized_discrete_divergence']<=.05,
                  'fine_pressure_improved_vs_control': p[2]<=control[2]}
        gates[kind] = checks
        comparison[kind] = {'velocity_errors': v, 'pressure_errors': p,
                            'control_pressure_errors': control, 'specialized_pressure_errors': specialized}
    gates['parity'] = complete and all(x['same_input'] and x['velocity_relative_l2']<=.005 and x['velocity_maximum_m_s']<=1e-4 for x in parity.values())
    gates['resources'] = complete and all(r['resource_passed'] for r in runs) and time.monotonic()-start<=1800 and common.disk_bytes(root)<=1024**3
    passed = complete and gates['parity'] and gates['resources'] and all(all(gates[k].values()) for k in ('f64','cpu','vulkan'))
    assert all(common.sha(p)==h for p,h in hashes.items())
    result = {'schema': 'periodic-continuity-solver-experiment-v1', 'completed': complete, 'passed': passed,
              'contract_sha256': common.sha(root/'contract.json'), 'source_sha256': hashes,
              'runs': runs, 'seeds': seeds, 'metrics': metrics, 'parity': parity,
              'gates': gates, 'comparison': comparison, 'wall_s': time.monotonic()-start,
              'independent_acceptance': False, 'original_beltrami_failed': True, 'clinical_acceptance': False}
    common.save(root/'results.json', result)
    print(json.dumps({'completed': complete, 'passed': passed, 'gates': gates, 'comparison': comparison}), flush=True)
    return passed


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output', required=True, type=Path)
    raise SystemExit(0 if main(p.parse_args().output) else 2)
