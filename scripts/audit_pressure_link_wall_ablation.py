#!/usr/bin/env python3
"""Reconstruct first/last updates and metrics for the fixed wall ablation."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np
import audit_pressure_oblique_link_closure as reference
from audit_fractional_angle_holdout import G, L, RHO, T, exact, flux, geometric_reference
from audit_sparse_pressure_replay import O, W
from audit_sparse_pressure_vulkan import field
from run_pressure_link_wall_ablation import CASES, NEW, OLD, ROOT, SOURCE


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path, width=19):
    with gzip.open(path, 'rb') as f:
        return np.frombuffer(f.read(), '<f8').reshape(-1, width)


def main():
    p = argparse.ArgumentParser()
    p.add_argument('fixtures', type=Path)
    p.add_argument('run_dir', type=Path)
    p.add_argument('output', type=Path)
    args = p.parse_args()
    run = json.loads((args.run_dir / 'run.json').read_text())
    if run['schema'] != 'pressure-link-wall-ablation-v1' or len(run['runs']) != 8:
        raise ValueError('incomplete ablation run')
    if sha(SOURCE) != run['source_sha256'] or sha(args.run_dir / 'baseline.py') != run['source_sha256']:
        raise ValueError('baseline source changed')
    original = SOURCE.read_text()
    if original.count(OLD) != 1 or (args.run_dir / 'halfway.py').read_text() != original.replace(OLD, NEW):
        raise ValueError('variant differs from the declared one-expression ablation')
    if sha(args.run_dir / 'halfway.py') != run['variant_sha256']:
        raise ValueError('variant hash changed')
    if sha(ROOT / 'docs/pressure-link-wall-ablation-plan.md') != run['plan_sha256']:
        raise ValueError('plan changed')
    if sha(ROOT / 'scripts/run_pressure_link_wall_ablation.py') != run['runner_sha256']:
        raise ValueError('runner changed')
    archive = json.loads((ROOT / 'docs/evidence/pressure-oblique-link-closure-run.json').read_text())
    for path, expected_hash in archive['source_sha256'].items():
        if sha(ROOT / path) != expected_hash:
            raise ValueError('archived research source changed: ' + path)
    inventory = json.loads((ROOT / 'docs/evidence/pressure-oblique-linkwise-feasibility-analysis.json').read_text())
    published = json.loads((ROOT / 'docs/evidence/pressure-oblique-link-closure-audit.json').read_text())
    original_bfl = reference.bfl_values
    results = {}; states = {}
    for name, key in CASES.items():
        fixture = args.fixtures / name
        expected_file = ('fractional-pressure-angle-holdout-run.json' if name in
                         ('fractional-8-cpu', 'fractional-16-cpu') else 'fractional-angle-timestep-run.json')
        expected = json.loads((ROOT / 'docs/evidence' / expected_file).read_text())['runs'][name]['outputs']
        for filename, digest in expected.items():
            if filename != 'report.json' and sha(fixture / filename) != digest:
                raise ValueError('fixture checksum mismatch')
        r = json.loads((fixture / 'report.json').read_text())
        idx = np.fromfile(fixture / 'indices.u32', '<u4')
        src = np.fromfile(fixture / 'sources.u32', '<u4').reshape(-1, 19)
        nodes = np.fromfile(fixture / 'nodes.u32', '<u4').reshape(-1, 3)
        original_mask = np.fromfile(fixture / 'original.u8', 'u1')
        initial = np.fromfile(fixture / 'initial.f32', '<f4').reshape(-1, 19).astype('f8')
        caps = inventory['cases'][f"n{r['n']}-1x-exact"]['links']
        for arm in ('baseline', 'halfway'):
            runkey = name + '-' + arm; row = run['runs'][runkey]; case = args.run_dir / runkey
            if row['exit_code'] != 0 or row['timeout'] or sha(case / 'report.json') != row['report_sha256']:
                raise ValueError('run status or report mismatch: ' + runkey)
            if sha(fixture / 'report.json') != row['fixture_report_sha256']:
                raise ValueError('fixture report changed after the run')
            report = json.loads((case / 'report.json').read_text())
            if report != json.loads((args.run_dir / (runkey + '.stdout')).read_text()):
                raise ValueError('stdout and report mismatch')
            for filename, digest in report['outputs'].items():
                if sha(case / filename) != digest:
                    raise ValueError('output checksum mismatch: ' + runkey)
            if sorted(report['cap_links'], key=lambda v: (v['cell'], v['direction'])) != caps:
                raise ValueError('cap inventory changed')
            if arm == 'halfway':
                reference.bfl_values = lambda old, inside, wall: [old[inside[row], int(O[q])] for row, _, q, _, _, _ in wall]
            else:
                reference.bfl_values = original_bfl
            first = np.tile(read(case / 'first.f64.gz'), (4, 1))
            before = np.tile(read(case / 'before.f64.gz'), (4, 1))
            before_pre = np.tile(read(case / 'before_pre.f64.gz'), (4, 1))
            terminal = np.tile(read(case / 'terminal.f64.gz'), (4, 1))
            terminal_pre = np.tile(read(case / 'terminal_pre.f64.gz'), (4, 1))
            ledger = read(case / 'ledger.f64.gz', 8)
            if len(ledger) != report['steps_completed']:
                raise ValueError('ledger length mismatch')
            first_ref, _, first_ledger, first_wall, first_col = reference.reconstruct(initial, initial, idx, src, nodes, original_mask, r, caps)
            final_ref, pre_ref, last_ledger, last_wall, last_col = reference.reconstruct(before, before_pre, idx, src, nodes, original_mask, r, caps)
            err = max(float(np.max(abs(first_ref - first))), float(np.max(abs(final_ref - terminal))),
                      float(np.max(abs(pre_ref - terminal_pre))))
            ledgerr = max(float(np.max(abs(first_ledger - ledger[0]))), float(np.max(abs(last_ledger - ledger[-1]))))
            if err > 1e-12 or ledgerr > 1e-17:
                raise ValueError('first/last reconstruction mismatch: ' + runkey)
            mask = original_mask[idx].astype(bool); scale = r['density_kg_m3'] * r['spacing_m']**3
            initial_mass = float(np.sum(initial[mask] + W) * scale)
            final_mass = float(np.sum(terminal[mask] + W) * scale)
            balance = abs(final_mass - initial_mass + float(ledger[:, :2].sum())) / initial_mass
            if abs(balance - report['mass_without_any_source_subtraction']) > 1e-12:
                raise ValueError('mass ledger mismatch')
            rho, v = field(terminal, r); orig, _, _, _, s, radial = geometric_reference(r)
            select = orig[idx] & (s[idx] >= .25 * L) & (s[idx] <= .75 * L)
            target = exact(radial[idx][select], T); norm = np.linalg.norm(target)
            u = v[select]; along = u[:, 0] * r['cos'] + u[:, 1] * r['sin']
            cross = -u[:, 0] * r['sin'] + u[:, 1] * r['cos']
            pref = G * (L / 2 - s[idx][select])
            pressure = (rho[select] - RHO) * (r['spacing_m'] / r['timestep_s'])**2 / 3
            den = RHO * r['timestep_s'] * 4 * r['spacing_m']
            flows = [-ledger[-1, 0] / den, ledger[-1, 1] / den]
            metrics = {'velocity_error': float(np.linalg.norm(along - target) / norm),
                       'pressure_error': float(np.linalg.norm(pressure - pref) / np.linalg.norm(pref)),
                       'transverse_fraction': float(np.linalg.norm(np.column_stack((cross, u[:, 2]))) / norm),
                       'port_flow_error': [float(abs(x - flux(T)) / flux(T)) for x in flows]}
            saved = report['reference_errors']
            if any(abs(metrics[k] - saved[k]) > 1e-12 for k in ('velocity_error', 'pressure_error', 'transverse_fraction')) or max(abs(np.array(metrics['port_flow_error']) - saved['port_flow_error'])) > 1e-12:
                raise ValueError('independent reference metric mismatch')
            if arm == 'baseline' and metrics != published['results'][key]['metrics']:
                raise ValueError('baseline does not reproduce published metrics')
            wall = abs(float(ledger[:, 3].sum())) / initial_mass
            collision = abs(float(ledger[:, 2].sum())) / initial_mass
            checks = {'completed': report['completed'], 'positive_terminal': bool(np.all(terminal[mask] + W > 0)),
                      'peak_mach': report['peak_mach_including_terminal'] <= .15,
                      'mass': balance <= 1e-8, 'wall_source': wall <= 1e-8, 'collision_source': collision <= 1e-8,
                      'cell_wall': max(first_wall, last_wall, report['max_cell_balance_population']) <= 1e-12,
                      'cell_collision': max(first_col, last_col, report['max_collision_balance_population']) <= 1e-12,
                      'velocity': metrics['velocity_error'] <= .05, 'pressure': metrics['pressure_error'] <= .1,
                      'transverse': metrics['transverse_fraction'] <= .01,
                      'flow': max(metrics['port_flow_error']) <= .1}
            results[runkey] = {'checks': checks, 'metrics': metrics, 'max_population_error': err,
                               'max_ledger_error_kg': ledgerr, 'mass_without_sources': balance,
                               'wall_source': wall, 'collision_source': collision}
            states[name, arm] = (v, select, norm)
    reference.bfl_values = original_bfl
    sensitivity = {}
    for arm in ('baseline', 'halfway'):
        a, b, c = [states[name, arm] for name in ('fractional-16-cpu', 'fractional-16-2x-cpu', 'fractional-16-4x-cpu')]
        if not np.array_equal(a[1], b[1]) or not np.array_equal(a[1], c[1]):
            raise ValueError('inconsistent selection')
        d12 = float(np.linalg.norm((a[0] - b[0])[a[1]]) / a[2]); d24 = float(np.linalg.norm((b[0] - c[0])[a[1]]) / a[2])
        sensitivity[arm] = {'velocity_1x_2x': d12, 'velocity_2x_4x': d24,
                            'passed': d12 <= .02 and d24 <= .02 and d24 <= d12}
        if any(abs(sensitivity[arm][k] - run['sensitivity'][arm][k]) > 1e-12 for k in ('velocity_1x_2x', 'velocity_2x_4x')):
            raise ValueError('timestep sensitivity mismatch')
    with args.output.open('x') as f:
        json.dump({'schema': 'pressure-link-wall-ablation-audit-v1', 'run_sha256': sha(args.run_dir / 'run.json'),
                   'audit_script_sha256': sha(Path(__file__)), 'reconstruction_status': 'passed',
                   'clinical_validation': False, 'cases': results, 'sensitivity': sensitivity}, f, indent=2, allow_nan=False)
        f.write('\n')


if __name__ == '__main__':
    main()
