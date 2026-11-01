#!/usr/bin/env python3
"""Run native cube controls or cylinder refinement. Development audit requires NumPy."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import subprocess

from audit_native_solid_patch import audit as audit_cube
from audit_native_solid_cylinder import audit as audit_cylinder, study


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--heart', type=Path, required=True)
    parser.add_argument('--solver', type=Path, required=True)
    parser.add_argument('--runtime-prefix', type=Path, required=True)
    parser.add_argument('--library-dir', type=Path, action='append', required=True)
    parser.add_argument('--build-record', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--shape', choices=('cube', 'cylinder'), default='cube')
    parser.add_argument('--first-divisions', type=int, choices=(2, 4), default=2,
                        help='cylinder study only: 2/4/8 original or 4/8/16 follow-up')
    args = parser.parse_args()
    if args.shape != 'cylinder' and args.first_divisions != 2:
        parser.error('--first-divisions applies only to the cylinder study')
    heart, solver, runtime, build = [p.resolve(strict=True) for p in (args.heart, args.solver, args.runtime_prefix, args.build_record)]
    libraries = [p.resolve(strict=True) for p in args.library_dir]
    os.mkdir(args.output, 0o700)
    root = args.output.resolve()
    matrix = [('coarse', 2, 100000., 100.), ('medium', 4, 100000., 100.),
              ('fine', 8, 100000., 100.), ('stiffness', 4, 200000., 100.),
              ('reverse', 4, 100000., -100.)]
    if args.shape == 'cylinder':
        matrix = [(f'n{n}', n, 100000., 100.) for n in (args.first_divisions, 2*args.first_divisions, 4*args.first_divisions)]
    rows = []
    for name, n, modulus, traction in matrix:
        prepared, run = root/(name+'-case'), root/(name+'-run')
        subprocess.run([str(heart), 'prepare-solid-demo', '--output', str(prepared), '--divisions', str(n),
                        '--young-modulus-pa', str(modulus), '--shape', args.shape,
                        '--pressure-pa' if args.shape == 'cylinder' else '--traction-pa', str(traction)], check=True, timeout=30)
        command = [str(heart), 'solid-3d', '--solver', str(solver), '--case', str(prepared/'case.json'),
                   '--runtime-prefix', str(runtime), '--build-record', str(build), '--output', str(run)]
        for path in libraries:
            command += ['--library-dir', str(path)]
        subprocess.run(command, check=True, timeout=150)
        result = (audit_cylinder if args.shape == 'cylinder' else audit_cube)(run, prepared/'analytical.json')
        encoded = (json.dumps(result, indent=2, allow_nan=False)+'\n').encode()
        with (run/'audit.json').open('xb') as stream:
            stream.write(encoded)
        rows.append({'case': name, 'audit_sha256': hashlib.sha256(encoded).hexdigest(), 'audit': result})
    if args.shape == 'cylinder':
        summary = study([x['audit'] for x in rows])
        summary['runner_sha256'] = hashlib.sha256(heart.read_bytes()).hexdigest()
        summary['case_audit_records'] = [{k: row[k] for k in ('case', 'audit_sha256')} for row in rows]
    else:
        summary = {'schema': 'heart-native-solid-acceptance-v1', 'passed': all(x['audit']['passed'] for x in rows),
                   'runner_sha256': hashlib.sha256(heart.read_bytes()).hexdigest(), 'cases': rows,
                   'scope': 'five synthetic static affine traction controls; exact declared native cell/Float32 coordinate mapping, unchanged displacement, reconstructed stress/energy/force limits; not non-affine convergence, dynamics, anatomical, cardiac tissue or clinical validation'}
    with (root/'acceptance.json').open('x') as stream:
        json.dump(summary, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps({'passed': summary['passed'], 'output': str(root/'acceptance.json')}))
    raise SystemExit(0 if summary['passed'] else 1)


if __name__ == '__main__':
    main()
