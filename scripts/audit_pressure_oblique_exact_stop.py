#!/usr/bin/env python3
"""Scalar reconstruction of the saved exact-cap endpoint diagnostic."""
import gzip
import hashlib
import json
import math
import sys
from pathlib import Path

import numpy as np
from audit_sparse_pressure_replay import C, W

ROOT = Path(__file__).resolve().parents[1]
RUN = Path('/dev/shm/heart-oblique-exact-cap-v1')
EXPECTED_RUN = '6eb71fe319389e2993bbc3e2d9e5aa1a85e6e1175a873a4119edfd153ce62d43'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def decode(path):
    with gzip.open(path, 'rb') as f:
        return np.frombuffer(f.read(), '<f8').reshape(-1, 19)


def moments(pop, offset):
    delta = offset + math.fsum(float(x) for x in pop)
    u = [math.fsum(float(pop[q]) * int(C[q, k]) for q in range(19)) / (1 + delta) for k in range(3)]
    return delta, u


def equilibrium(q, delta, velocity):
    cu = sum(velocity[k] * int(C[q, k]) for k in range(3))
    u2 = sum(x * x for x in velocity)
    return float(W[q]) * (delta + (1 + delta) * (3 * cu + 4.5 * cu * cu - 1.5 * u2))


def extrema(state, base, node_map, offset):
    least = (math.inf, None, None); largest = (-math.inf, None); negatives = 0; violations = 0
    for i, pop in enumerate(state):
        delta, velocity = moments(pop, offset)
        mach = math.sqrt(3 * sum(x * x for x in velocity))
        if mach > largest[0]: largest = (mach, i)
        violations += mach > .15
        for q in range(19):
            val = float(pop[q]) + float(W[q])
            negatives += val <= 0
            if val < least[0]: least = (val, i, q)
    def describe(i):
        index = int(base[i]); item = node_map.get(index)
        return {'dense_index': index, 'kind': 'pressure_ghost' if item else 'interior',
                'port': item[0] if item else None, 'true_fraction': item[1] if item else None,
                'bounded_fraction': item[2] if item else None}
    return {'minimum_population': {'value': least[0], 'direction': least[2], **describe(least[1])},
            'maximum_mach': {'value': largest[0], **describe(largest[1])},
            'nonpositive_populations': negatives, 'mach_over_limit_cells': violations}


def check_extrema(expected, measured):
    for name in ('minimum_population', 'maximum_mach'):
        assert abs(expected[name]['value'] - measured[name]['value']) <= 1e-10
        for key in ('dense_index', 'kind', 'port', 'true_fraction', 'bounded_fraction'):
            assert expected[name][key] == measured[name][key]
        if name == 'minimum_population': assert expected[name]['direction'] == measured[name]['direction']
    for name in ('nonpositive_populations', 'mach_over_limit_cells'):
        assert expected[name] == measured[name]


def main():
    out = Path(sys.argv[1]); analysis_path = out / 'analysis.json'
    analysis = json.loads(analysis_path.read_text()); assert sha(RUN / 'run.json') == EXPECTED_RUN == analysis['run_sha256']
    run = json.loads((RUN / 'run.json').read_text()); offset = float(np.float32(sum(W) - 1.)); results = {}
    for name, recorded in analysis['cases'].items():
        meta = run['cases'][name]; source = ROOT / meta['source']; case = RUN / name
        assert sha(RUN / (name + '.stdout')) == meta['stdout_sha256']
        rec = json.loads((case / 'report.json').read_text()); assert rec == json.loads((RUN / (name + '.stdout')).read_text())
        for file, digest in meta['input_hashes'].items(): assert sha(source / file) == digest
        assert sha(case / 'terminal.f64.gz') == rec['outputs']['terminal.f64.gz'] == recorded['source_terminal_sha256']
        cf_path = out / (name + '-bounded-ghosts.f64.gz'); assert sha(cf_path) == recorded['counterfactual_sha256']
        r = json.loads((source / 'report.json').read_text()); nx, ny, _ = r['dimensions']; plane = nx * ny
        full = np.fromfile(source / 'indices.u32', '<u4'); base = full[full < plane]; lookup = {int(d): i for i, d in enumerate(base)}
        nodes = np.fromfile(source / 'nodes.u32', '<u4').reshape(-1, 3); fractions = np.fromfile(source / 'fractions.f64', '<f8').reshape(-1, 2)
        mask = nodes[:, 0] < plane; nodes = nodes[mask]; fractions = fractions[mask]
        state = decode(case / 'terminal.f64.gz'); saved_cf = decode(cf_path); assert len(state) == len(base) and len(saved_cf) == len(nodes)
        local = state.copy(); max_exact = 0.; max_cf = 0.; errors = {1: [], 2: []}; node_map = {}
        scale = r['density_kg_m3'] * (r['spacing_m'] / r['timestep_s']) ** 2 / 3
        for j, node in enumerate(nodes):
            ghost, neighbor, port = map(int, node); gi = lookup[ghost]; ai = lookup[neighbor]
            true = float(fractions[j, 0]); bounded = float(np.float32(fractions[j, 1])); node_map[ghost] = (port, true, bounded)
            target = float(np.float32(r['pressure_pa'][port - 1] / scale)); adjacent = state[ai]; delta, velocity = moments(adjacent, offset)
            stencil = rec['stencil'][j]; assert stencil['ghost'] == ghost
            u = [0., 0., 0.]
            for dense, weight in zip(stencil['neighbors'], stencil['weights']):
                _, sample_u = moments(state[lookup[dense]], offset)
                for k in range(3): u[k] += weight * sample_u[k]
            for fraction, save, kind in ((true, state[gi], 'exact'), (bounded, saved_cf[j], 'bound')):
                dghost = delta + (target - delta) / fraction
                for q in range(19):
                    x = equilibrium(q, dghost, u) + float(adjacent[q]) - equilibrium(q, delta, velocity)
                    discrepancy = abs(x - float(save[q]))
                    if kind == 'exact': max_exact = max(max_exact, discrepancy)
                    else: max_cf = max(max_cf, discrepancy)
            local[gi] = saved_cf[j]
            ghost_delta, _ = moments(saved_cf[j], offset)
            errors[port].append(((1 - true) * delta + true * ghost_delta - target) * scale)
        assert max_exact <= 1e-10 and max_cf <= 1e-10
        check_extrema(recorded['exact'], extrema(state, base, node_map, offset))
        check_extrema(recorded['same_state_bounded'], extrema(local, base, node_map, offset))
        proxy_error = 0.
        for port, values in errors.items():
            rms = math.sqrt(math.fsum(x*x for x in values) / len(values)); peak = max(map(abs, values))
            saved = recorded['true_cap_proxy_error'][str(port)]
            proxy_error = max(proxy_error, abs(rms - saved['rms_pa']), abs(peak - saved['maximum_absolute_pa']))
        assert proxy_error <= 1e-4
        assert rec['stopped_reason'] == recorded['reason'] and rec['steps_completed'] == recorded['step']
        assert abs(rec['terminal_mach'] - recorded['exact']['maximum_mach']['value']) <= 1e-10
        results[name] = {'exact_population_error': max_exact, 'bounded_population_error': max_cf, 'proxy_error_pa': proxy_error,
                         'exact': recorded['exact'], 'same_state_bounded': recorded['same_state_bounded']}
    audit = {'schema': 'pressure-oblique-exact-stop-audit-v1', 'status': 'passed', 'analysis_sha256': sha(analysis_path),
             'run_sha256': EXPECTED_RUN, 'audit_script_sha256': sha(Path(__file__)), 'results': results}
    (out / 'audit.json').write_text(json.dumps(audit, indent=2, allow_nan=False) + '\n')
    print(json.dumps({'status': audit['status'], 'cases': len(results),
                      'maximum_population_discrepancy': max(max(x['exact_population_error'], x['bounded_population_error']) for x in results.values()),
                      'maximum_proxy_error_pa': max(x['proxy_error_pa'] for x in results.values())}))


if __name__ == '__main__':
    main()
