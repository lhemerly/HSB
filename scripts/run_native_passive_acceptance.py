#!/usr/bin/env python3
"""Analytical finite-strain controls for the external native solid adapter."""
import argparse
import json
import os
from pathlib import Path
import shutil
import subprocess
import numpy as np
from audit_native_solid_patch import load, source_mesh, sha
from audit_native_passive_solid import audit, exterior
from vtk_inline_reference import InlineVtk

ROOT = Path(__file__).resolve().parents[1]


def stretches(loading, traction, modulus, poisson):
    bulk = modulus / (3 * (1 - 2 * poisson))
    mu = modulus / (2 * (1 + poisson))
    a = traction / bulk / (1 if loading == 'hydrostatic' else 3)
    jacobian = a + np.sqrt(a * a + 1)
    if loading == 'hydrostatic':
        return np.full(3, jacobian ** (1 / 3))
    # Cauchy stress (traction,0,0), equal transverse stretches. The
    # positive longitudinal root is unique since x^2-J/x is increasing.
    lo, hi = 1e-6, 100.
    for _ in range(160):
        mid = (lo + hi) / 2
        if mu * jacobian ** (-5 / 3) * (mid * mid - jacobian / mid) < traction:
            lo = mid
        else:
            hi = mid
    axial = (lo + hi) / 2
    return np.array([axial, np.sqrt(jacobian / axial), np.sqrt(jacobian / axial)])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--heart', type=Path, required=True)
    parser.add_argument('--native-config', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    heart = args.heart.resolve(strict=True)
    native = load(args.native_config)
    os.umask(0o077)
    args.output.mkdir(mode=0o700)
    root = args.output.resolve()
    protocol_path = ROOT / 'docs/evidence/native-passive-solid-balance-protocol.json'
    protocol = load(protocol_path)
    shutil.copyfile(protocol_path, root / 'protocol.json')
    records = []
    for n in (2, 4, 8):
        for loading, traction in [('hydrostatic', 10000.), ('uniaxial', 10000.), ('uniaxial', -10000.), ('uniaxial', 50000.)]:
            label = f'{loading}-{traction:g}-n{n}'
            case_dir, run_dir = root / (label + '-case'), root / (label + '-run')
            with (root / (label + '-prepare.log')).open('x') as log:
                subprocess.run([str(heart), 'prepare-solid-demo', '--divisions', str(n), '--traction-pa', str(traction), '--output', str(case_dir)], stdout=log, stderr=subprocess.STDOUT, timeout=30, check=True)
            case = load(case_dir / 'case.json')
            points, cells = source_mesh((case_dir / 'mesh.vtu').read_bytes())
            case['schema'] = 'heart-native-neo-hookean-solid-case-v1'
            for group in case['boundaries']:
                if group['type'] == 'normal_traction':
                    group['type'] = 'follower_pressure'
                    group['pressure_pa'] = -group.pop('outward_pa')
            if loading == 'hydrostatic':
                keys = exterior(points, cells)
                for axis in (1, 2):
                    faces = [[int(v) for v in f] for f in keys if all(points[v, axis] == .01 for v in f)]
                    assert faces
                    case['boundaries'].append({'type': 'follower_pressure', 'pressure_pa': -traction, 'faces': faces})
            (case_dir / 'case.json').write_text(json.dumps(case, indent=2) + '\n')
            target_stretch = stretches(loading, traction, case['young_modulus_pa'], case['poisson_ratio'])
            reference = {'schema': 'heart-neo-hookean-analytical-reference-v1', 'loading': loading, 'outward_cauchy_traction_pa': traction,
                         'stretches': target_stretch.tolist(), 'divisions': n, 'length_m': .01,
                         'constitutive_model': 'split neo-Hookean plus ST91 volumetric penalty',
                         'scope': 'Homogeneous finite-strain equilibrium, not a patient or convergence study.'}
            (case_dir / 'analytical.json').write_text(json.dumps(reference, indent=2) + '\n')
            command = [str(heart), 'solid-3d', '--solver', native['solver'], '--case', str(case_dir / 'case.json'),
                       '--runtime-prefix', native['runtime_prefix'], '--build-record', native['build_record'],
                       '--linear-backend', 'petsc-gamg', '--output', str(run_dir)]
            for path in native['library_directories']:
                command.extend(['--library-dir', path])
            with (root / (label + '-run.log')).open('x') as log:
                subprocess.run(command, stdout=log, stderr=subprocess.STDOUT, timeout=180, check=True)
            balance = audit(run_dir, protocol)
            (root / (label + '-audit.json')).write_text(json.dumps(balance, indent=2) + '\n')
            expected = points * (target_stretch - 1)
            error = 0.
            for step in (1, 2):
                u = InlineVtk((run_dir / f'native/1-procs/result_{step:03}.vtu').read_bytes()).array('PointData', 'Displacement')
                error = max(error, float(np.max(np.abs(u - expected))))
            limit = protocol['gates']['analytical_displacement_absolute_m'] + protocol['gates']['analytical_displacement_relative_error'] * float(np.max(np.abs(expected)))
            records.append({'case': label, 'vertices': len(points), 'tetrahedra': len(cells),
                            'stretches': target_stretch.tolist(), 'maximum_component_error_m': error,
                            'component_limit_m': limit, 'independent_balance_passed': balance['passed'],
                            'passed': balance['passed'] and error <= limit,
                            'case_sha256': sha((case_dir / 'case.json').read_bytes()),
                            'execution_sha256': sha((run_dir / 'execution.json').read_bytes())})
            print(json.dumps(records[-1]), flush=True)
    result = {'schema': 'heart-native-passive-analytical-acceptance-v1', 'passed': all(r['passed'] for r in records),
              'cases': records, 'runner_sha256': sha(heart.read_bytes()), 'protocol_sha256': sha(protocol_path.read_bytes()),
              'scope': 'Native nonlinear/follower-pressure analytical and independent equilibrium controls; no anatomical, spatial-convergence or medical validation.'}
    (root / 'acceptance.json').write_text(json.dumps(result, indent=2) + '\n')
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
