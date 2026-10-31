#!/usr/bin/env python3
"""Extended endpoint-stage control on every sample of a synthetic circuit."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import tempfile

from compare_svzerod_chamber_valve import FIXTURE_SHA, MODULE_SHA, digest, max_errors, read_external, values
from diagnose_svzerod_valve_stages import valve_diagnostics


def dense_reference(substeps, samples_per_cycle=25_600):
    if substeps % samples_per_cycle:
        raise ValueError('reference step does not divide the output interval')
    h, a = 1.0 / substeps, 1.2
    stride = substeps // samples_per_cycle
    output = []
    def rhs(t, volume):
        v = values(t, volume)
        return v[5] - v[4]
    for i in range(3 * substeps + 1):
        t = i * h
        if i % stride == 0:
            output.append(values(t, a))
        if i == 3 * substeps:
            break
        k1 = rhs(t, a)
        k2 = rhs(t + h / 2, a + h * k1 / 2)
        k3 = rhs(t + h / 2, a + h * k2 / 2)
        k4 = rhs(t + h, a + h * k3)
        a += h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
    return output


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('module', type=Path)
    parser.add_argument('new_output', type=Path)
    args = parser.parse_args()
    if args.new_output.exists():
        raise SystemExit('refusing to overwrite output')
    root = Path(__file__).resolve().parent.parent
    fixture = root / 'crates/hemo-solver-0d/tests/fixtures/svzerod-two-chamber.json'
    if digest(fixture) != FIXTURE_SHA or digest(args.module) != MODULE_SHA:
        raise SystemExit('fixture or external solver module hash mismatch')
    base = json.loads(fixture.read_text())
    coarse, fine = dense_reference(128_000), dense_reference(256_000)
    result = {'schema': 'heart-svzerod-valve-control-refinement-v1',
              'scope': 'endpoint-stage refinement on one synthetic circuit, not clinical validation',
              'fixture_sha256': FIXTURE_SHA, 'external_module_sha256': MODULE_SHA,
              'script_sha256': digest(Path(__file__)),
              'reference_script_sha256': digest(root / 'scripts/compare_svzerod_chamber_valve.py'),
              'stage_script_sha256': digest(root / 'scripts/diagnose_svzerod_valve_stages.py'),
              'reference_substeps_per_cycle': [128_000, 256_000],
              'reference_max_errors': max_errors(coarse, fine), 'runs': []}
    env = dict(os.environ, PYTHONPATH=str(args.module.resolve().parent))
    with tempfile.TemporaryDirectory(prefix='heart-svzerod-valve-refinement-') as tmp:
        tmp = Path(tmp)
        for intervals in (6400, 12_800, 25_600):
            config = json.loads(json.dumps(base))
            config['simulation_parameters']['number_of_time_pts_per_cardiac_cycle'] = intervals + 1
            config['simulation_parameters']['rho_infty'] = 0.0
            inp, csv = tmp/'case.json', tmp/'external.csv'
            inp.write_text(json.dumps(config))
            subprocess.run(['python3', '-c', 'import svzerod; svzerod.run_simulation_cli()',
                            str(inp), str(csv)], env=env, check=True)
            rows, duplicate = read_external(csv, intervals)
            result['runs'].append({
                'rho_infty': 0.0, 'intervals_per_cycle': intervals,
                'output_sha256': digest(csv),
                'max_errors_vs_reference': max_errors(rows, fine[::25_600 // intervals]),
                'valves': valve_diagnostics(rows, 1.0, intervals),
                'max_volume_error': max(abs(row[0] + row[1] - 2.2) for row in rows),
                'valve_in_out_max_error': duplicate})
    result['predeclared_checks'] = {
        'reference_refinement': max(result['reference_max_errors'].values()) < 1e-8,
        'valve_constraints': all(max(v['maximum_stage_residual'], v['maximum_endpoint_residual']) < 1e-8
                                 for r in result['runs'] for v in r['valves'].values()),
        'conservation': all(max(r['max_volume_error'], r['valve_in_out_max_error']) < 1e-8
                            for r in result['runs']),
        'finest_grid_fields_match_reference': max(result['runs'][-1]['max_errors_vs_reference'].values()) < 1e-4}
    with args.new_output.open('x') as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
    if not all(result['predeclared_checks'].values()):
        raise SystemExit('refinement failed declared checks; see output')


if __name__ == '__main__':
    main()
