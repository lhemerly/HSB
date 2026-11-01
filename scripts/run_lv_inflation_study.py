#!/usr/bin/env python3
"""Reproduce a predeclared native LV temporal grid; requires NumPy for audit."""
import argparse
import json
import os
from pathlib import Path
import subprocess

from audit_lv_inflation import audit, study


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('heart', 'solver', 'runtime-prefix', 'build-record', 'output'):
        parser.add_argument('--'+name, type=Path, required=True)
    parser.add_argument('--case-dir', type=Path, default=Path(__file__).resolve().parents[1]/'examples/svmultiphysics-lv')
    parser.add_argument('--library-dir', type=Path, action='append', required=True)
    parser.add_argument('--first-time-step', type=float, choices=(.01, .005), default=.01)
    parser.add_argument('--with-sensitivity', action='store_true')
    args = parser.parse_args()
    heart, solver, runtime, build, case = [p.resolve(strict=True) for p in (args.heart, args.solver, args.runtime_prefix, args.build_record, args.case_dir)]
    libraries = [p.resolve(strict=True) for p in args.library_dir]
    os.mkdir(args.output, 0o700)
    root = args.output.resolve()
    grids = [args.first_time_step/i for i in (1, 2, 4)]
    cases = [(f'grid-{i}', dt, 1000., 10000.) for i, dt in enumerate(grids)]
    if args.with_sensitivity:
        cases += [('lower-pressure', .01, 500., 10000.), ('stiffer', .01, 1000., 20000.)]
    rows = {}
    for name, dt, pressure, modulus in cases:
        command = [str(heart), 'inflate-lv', '--solver', str(solver), '--case-dir', str(case),
                   '--runtime-prefix', str(runtime), '--build-record', str(build), '--time-step', str(dt),
                   '--end-pressure-pa', str(pressure), '--young-modulus-pa', str(modulus), '--output', str(root/name)]
        for path in libraries:
            command += ['--library-dir', str(path)]
        subprocess.run(command, check=True, timeout=150)
        rows[name] = audit(root/name)[0]
        with (root/name/'audit.json').open('x') as stream:
            json.dump(rows[name], stream, indent=2, allow_nan=False)
            stream.write('\n')
    result = study([root/f'grid-{i}' for i in range(3)])
    result['sensitivity_runs'] = {k: v for k, v in rows.items() if not k.startswith('grid-')}
    with (root/'study.json').open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps({'passed': result['passed'], 'output': str(root/'study.json')}))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
