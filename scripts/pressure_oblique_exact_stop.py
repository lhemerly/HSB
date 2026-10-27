#!/usr/bin/env python3
"""Localize exact-cap endpoint failures and evaluate a same-state counterfactual."""
import gzip
import hashlib
import json
import sys
from pathlib import Path

import numpy as np
from audit_sparse_pressure_replay import C, W

ROOT = Path(__file__).resolve().parents[1]
RUN = Path('/dev/shm/heart-oblique-exact-cap-v1')
RUN_SHA = '6eb71fe319389e2993bbc3e2d9e5aa1a85e6e1175a873a4119edfd153ce62d43'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def equilibrium(delta, velocity):
    cu = velocity @ C.T
    speed = np.sum(velocity * velocity, axis=1)
    return W[None, :] * (delta[:, None] + (1 + delta[:, None]) * (3 * cu + 4.5 * cu * cu - 1.5 * speed[:, None]))


def extrema(state, base, ghosts, fractions, density_offset):
    p = state + W
    density = 1 + density_offset + state.sum(axis=1)
    velocity = (state @ C) / density[:, None]
    mach = np.linalg.norm(velocity, axis=1) * np.sqrt(3.)
    def label(row):
        j = ghosts.get(int(base[row]))
        return {'dense_index': int(base[row]), 'kind': 'pressure_ghost' if j is not None else 'interior',
                'port': int(fractions[j, 2]) if j is not None else None,
                'true_fraction': float(fractions[j, 0]) if j is not None else None,
                'bounded_fraction': float(fractions[j, 1]) if j is not None else None}
    cell, direction = np.unravel_index(int(np.argmin(p)), p.shape)
    peak = int(np.argmax(mach))
    return {'minimum_population': {'value': float(p[cell, direction]), 'direction': int(direction), **label(cell)},
            'maximum_mach': {'value': float(mach[peak]), **label(peak)},
            'nonpositive_populations': int(np.count_nonzero(p <= 0)),
            'mach_over_limit_cells': int(np.count_nonzero(mach > .15))}


def main():
    output = Path(sys.argv[1]); output.mkdir()
    assert sha(RUN / 'run.json') == RUN_SHA
    run = json.loads((RUN / 'run.json').read_text())
    rows = {}
    offset = float(np.float32(W.sum() - 1.))
    for name in ('n8-1x-exact', 'n16-1x-exact', 'n16-2x-exact', 'n16-4x-exact'):
        meta = run['cases'][name]; source = ROOT / meta['source']; case = RUN / name
        assert sha(RUN / (name + '.stdout')) == meta['stdout_sha256']
        rec = json.loads((case / 'report.json').read_text())
        assert rec == json.loads((RUN / (name + '.stdout')).read_text())
        for file, digest in meta['input_hashes'].items():
            assert sha(source / file) == digest
        assert sha(case / 'terminal.f64.gz') == rec['outputs']['terminal.f64.gz']
        r = json.loads((source / 'report.json').read_text())
        nx, ny, _ = r['dimensions']; plane = nx * ny
        idx = np.fromfile(source / 'indices.u32', '<u4'); base = idx[idx < plane]
        nodes = np.fromfile(source / 'nodes.u32', '<u4').reshape(-1, 3)
        q = np.fromfile(source / 'fractions.f64', '<f8').reshape(-1, 2)
        mask = nodes[:, 0] < plane; nodes = nodes[mask]; q = q[mask]
        true = q[:, 0]; bounded = q[:, 1].astype('f4').astype('f8')
        lookup = {int(x): i for i, x in enumerate(base)}
        ghost = np.array([lookup[int(n)] for n in nodes[:, 0]])
        adjacent = np.array([lookup[int(n)] for n in nodes[:, 1]])
        stencils = rec['stencil']; assert len(stencils) == len(nodes)
        selected = np.array([[lookup[x] for x in s['neighbors']] for s in stencils])
        weights = np.array([s['weights'] for s in stencils])
        assert np.array_equal(nodes[:, 0], [s['ghost'] for s in stencils])
        with gzip.open(case / 'terminal.f64.gz', 'rb') as f:
            state = np.frombuffer(f.read(), '<f8').reshape(-1, 19).copy()
        assert len(state) == len(base) and np.isfinite(state).all()
        a = state[adjacent]; d = offset + a.sum(axis=1); u = (a @ C) / (1 + d)[:, None]
        samples = state[selected]; su = (samples @ C) / (1 + offset + samples.sum(axis=2))[:, :, None]
        desired = (su * weights[:, :, None]).sum(axis=1)
        scale = r['density_kg_m3'] * (r['spacing_m'] / r['timestep_s']) ** 2 / 3
        target = (np.asarray(r['pressure_pa']) / scale).astype('f4').astype('f8')[nodes[:, 2] - 1]
        exact_d = d + (target - d) / true
        bound_d = d + (target - d) / bounded
        exact = equilibrium(exact_d, desired) + a - equilibrium(d, u)
        alternate = equilibrium(bound_d, desired) + a - equilibrium(d, u)
        mismatch = float(np.max(abs(exact - state[ghost]))); assert mismatch <= 1e-12
        cf = state.copy(); cf[ghost] = alternate
        with gzip.open(output / (name + '-bounded-ghosts.f64.gz'), 'xb', compresslevel=6) as f:
            f.write(np.asarray(alternate, '<f8').tobytes())
        pressure_error = ((1 - true) * d + true * (offset + alternate.sum(axis=1)) - target) * scale
        per_port = {}
        for port in (1, 2):
            errors = pressure_error[nodes[:, 2] == port]
            assert len(errors)
            per_port[str(port)] = {'rms_pa': float(np.sqrt(np.mean(errors ** 2))), 'maximum_absolute_pa': float(np.max(abs(errors)))}
        details = np.column_stack((true, bounded, nodes[:, 2]))
        mapping = {int(n): i for i, n in enumerate(nodes[:, 0])}
        rows[name] = {'reason': rec['stopped_reason'], 'step': rec['steps_completed'], 'requested': rec['steps_requested'],
                      'exact_reconstruction_max_abs': mismatch, 'exact': extrema(state, base, mapping, details, offset),
                      'same_state_bounded': extrema(cf, base, mapping, details, offset), 'true_cap_proxy_error': per_port,
                      'source_terminal_sha256': rec['outputs']['terminal.f64.gz'], 'counterfactual_sha256': sha(output / (name + '-bounded-ghosts.f64.gz'))}
    result = {'schema': 'pressure-oblique-exact-stop-v1', 'run_sha256': RUN_SHA, 'script_sha256': sha(Path(__file__)),
              'plan_sha256': sha(ROOT / 'docs/pressure-oblique-exact-stop-diagnostic-plan.md'), 'cases': rows}
    (output / 'analysis.json').write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print(json.dumps(rows, indent=2, allow_nan=False))


if __name__ == '__main__':
    main()
