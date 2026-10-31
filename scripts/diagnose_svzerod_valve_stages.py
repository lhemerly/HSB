#!/usr/bin/env python3
"""Reconstruct generalized-alpha valve constraints on a synthetic closed loop."""
import argparse
import json
import math
import os
from pathlib import Path
import subprocess
import tempfile

from compare_svzerod_chamber_valve import (
    FIXTURE_SHA, MODULE_SHA, digest, max_errors, read_external, reference,
)


def valve_diagnostics(rows, alpha, intervals):
    if len(rows) < 2 or not 0 < alpha <= 1 or intervals <= 0:
        raise ValueError('invalid stage diagnostic input')
    report = {}
    for name, sign, field, rforward, rreverse in (
            ('ab', 1.0, 4, 0.5, 5.0), ('ba', -1.0, 5, 1.0, 10.0)):
        stage, endpoint, wrong = [], [], []
        for i in range(1, len(rows)):
            old, new = rows[i - 1], rows[i]
            dp_new = sign * (new[2] - new[3])
            dp_old = sign * (old[2] - old[3])
            dp_stage = dp_old + alpha * (dp_new - dp_old)
            q_stage = old[field] + alpha * (new[field] - old[field])
            stage.append(abs(dp_stage - q_stage * (rforward if dp_stage > 0 else rreverse)))
            endpoint.append(abs(dp_new - new[field] * (rforward if dp_new > 0 else rreverse)))
            if dp_new * new[field] < -1e-15:
                wrong.append(i / intervals)
        if not all(math.isfinite(x) for x in stage + endpoint):
            raise ValueError('nonfinite valve constraint')
        worst = max(range(len(endpoint)), key=endpoint.__getitem__)
        report[name] = {'maximum_stage_residual': max(stage),
                        'maximum_endpoint_residual': max(endpoint),
                        'worst_endpoint_time': (worst + 1) / intervals,
                        'wrong_direction_count': len(wrong),
                        'wrong_direction_first_times': wrong[:10]}
    return report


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
    fine = reference(128_000)
    env = dict(os.environ, PYTHONPATH=str(args.module.resolve().parent))
    output = {'schema': 'heart-svzerod-valve-stage-diagnostic-v1',
              'scope': 'one synthetic closed circuit; not clinical or general solver validation',
              'fixture_sha256': FIXTURE_SHA, 'external_module_sha256': MODULE_SHA,
              'diagnostic_script_sha256': digest(Path(__file__)),
              'reference_script_sha256': digest(root / 'scripts/compare_svzerod_chamber_valve.py'),
              'runs': []}
    with tempfile.TemporaryDirectory(prefix='heart-svzerod-valve-stage-') as tmp:
        tmp = Path(tmp)
        for rho in (0.5, 0.0):
            alpha = 1.0 / (1.0 + rho)
            for intervals in (400, 800, 1600, 3200):
                config = json.loads(json.dumps(base))
                settings = config['simulation_parameters']
                settings['number_of_time_pts_per_cardiac_cycle'] = intervals + 1
                settings['rho_infty'] = rho
                inp, csv = tmp/'case.json', tmp/'external.csv'
                inp.write_text(json.dumps(config))
                subprocess.run(['python3', '-c', 'import svzerod; svzerod.run_simulation_cli()',
                                str(inp), str(csv)], env=env, check=True)
                rows, duplicate = read_external(csv, intervals)
                output['runs'].append({
                    'rho_infty': rho, 'alpha_f': alpha, 'intervals_per_cycle': intervals,
                    'output_sha256': digest(csv), 'valves': valve_diagnostics(rows, alpha, intervals),
                    'max_errors_vs_reference': max_errors(rows, fine[::3200 // intervals]),
                    'max_volume_error': max(abs(row[0] + row[1] - 2.2) for row in rows),
                    'valve_in_out_max_error': duplicate})
    control = [r for r in output['runs'] if r['rho_infty'] == 0.0]
    output['predeclared_checks'] = {
        'all_reconstructed_stage_residuals_below_limit': all(
            v['maximum_stage_residual'] < 1e-8 for r in output['runs'] for v in r['valves'].values()),
        'control_endpoint_residuals_below_limit': all(
            v['maximum_endpoint_residual'] < 1e-8 for r in control for v in r['valves'].values()),
        'finest_control_fields_match_reference': max(control[-1]['max_errors_vs_reference'].values()) < 1e-4,
        'volume_and_valve_flow_conservation': all(
            max(r['max_volume_error'], r['valve_in_out_max_error']) < 1e-8 for r in output['runs'])}
    with args.new_output.open('x') as stream:
        json.dump(output, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
    if not all(output['predeclared_checks'].values()):
        raise SystemExit('diagnostic failed declared checks; see output')


if __name__ == '__main__':
    main()
