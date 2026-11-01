#!/usr/bin/env python3
"""Run native finite-pressure LV filling on three time grids through Rust."""
import argparse
import json
from pathlib import Path
import subprocess


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('heart', type=Path)
    p.add_argument('solver', type=Path)
    p.add_argument('coupled_baseline', type=Path)
    p.add_argument('new_output', type=Path)
    p.add_argument('--with-controls', action='store_true')
    args = p.parse_args()
    heart, solver, base = [v.resolve() for v in (args.heart, args.solver, args.coupled_baseline)]
    previous = json.loads((base/'execution.json').read_text())
    assert previous['schema'] == 'heart-svmultiphysics-lv-coupled-v1'
    out = args.new_output.resolve()
    out.mkdir()
    common = [str(heart), 'fill-lv', '--solver', str(solver), '--case-dir', str(base/'original-case'),
              '--runtime-prefix', previous['runtime_prefix_asserted'], '--build-record', str(base/'build-record.json'),
              '--zero-d-library', str(base/'case/libsvzero_interface.so'),
              '--zero-d-build-record', str(base/'zero-d-build-record.json')]
    for path in previous['library_directories_asserted']:
        common += ['--library-dir', path]
    cases = [('coarse', ['--time-step', '0.01']), ('medium', ['--time-step', '0.005']), ('fine', ['--time-step', '0.0025'])]
    if args.with_controls:
        cases += [('lower-pressure', ['--source-pressure-pa', '500']), ('higher-resistance', ['--resistance-pa-s-m3', '40000000'])]
    plan = {'schema': 'heart-lv-filling-study-plan-v1', 'time_steps_s': [.01, .005, .0025],
            'source_pressure_pa': 1000., 'resistance_pa_s_m3': 2e7, 'duration_s': 1.,
            'native_gates': 'every requested step: final nonlinear residual strictly below 1e-9; no native linear warning; positive reconstructed Jacobians',
            'volume_gate': 'maximum absolute difference of trapezoidal cumulative inflow and mesh cavity-volume increase <= 0.001 times final mesh volume increase',
            'temporal_gates': {'all_reduction_ratios_maximum': .70, 'fine_normalized_l2_difference': {'Displacement': .02, 'Velocity': .05, 'Cauchy_stress': .05, 'LV_pressure': .02, 'LV_flow': .02}},
            'cases': [{'name': name, 'options': opts} for name, opts in cases],
            'scope': 'synthetic passive filling, not full cardiac cycles, independently justified patient parameters or medical validation'}
    (out/'plan.json').write_text(json.dumps(plan, indent=2)+'\n')
    results = []
    for name, opts in cases:
        with (out/(name+'-runner.log')).open('x') as log:
            process = subprocess.run([*common, *opts, '--output', str(out/name)], stdout=log, stderr=subprocess.STDOUT, timeout=135)
        results.append({'name': name, 'exit_code': process.returncode})
        print(json.dumps(results[-1]), flush=True)
    (out/'execution.json').write_text(json.dumps(results, indent=2)+'\n')
    if any(r['exit_code'] for r in results):
        raise SystemExit('one or more runs failed; preserve and inspect their receipts')


if __name__ == '__main__':
    main()
