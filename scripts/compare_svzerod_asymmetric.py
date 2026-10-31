#!/usr/bin/env python3
"""Compare a synthetic asymmetric chamber against a pinned external solver."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

from compare_svzerod_chamber_valve import (FIXTURE_SHA, MODULE_SHA, digest, max_errors,
                                           read_external, read_heart)


def values(t, a):
    phase = t % 1.0
    if phase < .12:
        activation = .5 * (1 - math.cos(math.pi * phase / .12))
    elif phase < .4:
        activation = .5 * (1 + math.cos(math.pi * (phase - .12) / .28))
    else:
        activation = 0.
    b = 2.2 - a
    pa, pb = (1 + 3 * activation) * (a - .5), 2 * (b - .5)
    delta = pa - pb
    return (a, b, pa, pb, delta / (.5 if delta >= 0 else 5),
            -delta / (1 if delta <= 0 else 10))


def reference(substeps):
    if substeps % 12_800:
        raise ValueError('reference step must divide sample grid')
    step, a, result = 1. / substeps, 1.2, []
    stride = substeps // 12_800
    def rhs(t, a):
        state = values(t, a)
        return state[5] - state[4]
    for i in range(3 * substeps + 1):
        t = i * step
        if i % stride == 0:
            result.append(values(t, a))
        if i == 3 * substeps:
            break
        k1 = rhs(t, a); k2 = rhs(t + step/2, a + step*k1/2)
        k3 = rhs(t + step/2, a + step*k2/2); k4 = rhs(t + step, a + step*k3)
        a += step * (k1 + 2*k2 + 2*k3 + k4) / 6
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('module', type=Path)
    parser.add_argument('heart', type=Path)
    parser.add_argument('new_output', type=Path)
    args = parser.parse_args()
    if args.new_output.exists():
        raise SystemExit('refusing to overwrite output')
    root = Path(__file__).resolve().parent.parent
    fixture = root / 'crates/hemo-solver-0d/tests/fixtures/svzerod-two-chamber.json'
    if digest(fixture) != FIXTURE_SHA or digest(args.module) != MODULE_SHA:
        raise SystemExit('fixture or external solver hash mismatch')
    base = json.loads(fixture.read_text())
    activation = base['chambers'][0]['activation_function']
    activation.update(contract_duration=.12, relax_start=.12, relax_duration=.28)
    base['simulation_parameters']['rho_infty'] = 0.0
    coarse, fine = reference(128_000), reference(256_000)
    output = {'schema': 'heart-svzerod-asymmetric-chamber-v1',
              'scope': 'synthetic two-chamber numerical comparison; not physiological or clinical validation',
              'fixture_sha256': FIXTURE_SHA, 'external_module_sha256': MODULE_SHA,
              'heart_binary_sha256': digest(args.heart), 'script_sha256': digest(Path(__file__)),
              'reference_substeps_per_cycle': [128_000, 256_000],
              'reference_max_errors': max_errors(coarse, fine), 'runs': []}
    env = dict(os.environ, PYTHONPATH=str(args.module.resolve().parent))
    with tempfile.TemporaryDirectory(prefix='heart-asymmetric-') as tmp:
        tmp = Path(tmp)
        for intervals in (1600, 3200, 6400, 12_800):
            base['simulation_parameters']['number_of_time_pts_per_cardiac_cycle'] = intervals + 1
            inp, csv = tmp/'case.json', tmp/'external.csv'
            inp.write_text(json.dumps(base))
            subprocess.run(['python3', '-c', 'import svzerod; svzerod.run_simulation_cli()',
                            str(inp), str(csv)], env=env, check=True, timeout=180)
            ext, duplicate = read_external(csv, intervals)
            proc = subprocess.run([str(args.heart.resolve()), str(intervals)],
                                  capture_output=True, text=True, check=True, timeout=180)
            heart = read_heart(proc.stdout, intervals)
            expected = fine[::12_800 // intervals]
            output['runs'].append({'intervals_per_cycle': intervals,
                'external_csv_sha256': digest(csv), 'heart_stdout_sha256': hashlib.sha256(proc.stdout.encode()).hexdigest(),
                'heart_vs_reference': max_errors(heart, expected),
                'external_vs_reference': max_errors(ext, expected),
                'heart_vs_external': max_errors(heart, ext),
                'external_valve_flow_mismatch': duplicate,
                'heart_volume_error': max(abs(r[0] + r[1] - 2.2) for r in heart),
                'external_volume_error': max(abs(r[0] + r[1] - 2.2) for r in ext)})
    runs = output['runs']
    output['predeclared_checks'] = {
        'reference_refinement': max(output['reference_max_errors'].values()) < 1e-8,
        'heart_matches_reference': all(max(r['heart_vs_reference'].values()) < 2e-7 for r in runs),
        'finest_external_matches_reference': max(runs[-1]['external_vs_reference'].values()) < 1e-4,
        'volume_conservation': all(max(r['heart_volume_error'], r['external_volume_error']) < 1e-8 for r in runs),
        'external_valve_flow_continuity': all(r['external_valve_flow_mismatch'] < 1e-8 for r in runs)}
    with args.new_output.open('x') as stream:
        json.dump(output, stream, indent=2, sort_keys=True, allow_nan=False); stream.write('\n')
    print(json.dumps(output['predeclared_checks'], sort_keys=True))
    if not all(output['predeclared_checks'].values()):
        raise SystemExit('comparison failed; see output')


if __name__ == '__main__':
    main()
