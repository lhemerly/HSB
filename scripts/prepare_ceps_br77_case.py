#!/usr/bin/env python3
"""Build an unexecuted CEPS 25.07.04 BR77 slab candidate from audited inputs."""
import hashlib
import json
from pathlib import Path
import shutil
import sys

import audit_ceps_br77_stimulus


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(source, stimulus, destination, factor):
    if factor not in (1, 2):
        raise ValueError('time factor must be 1 or 2')
    audit_ceps_br77_stimulus.audit(source, stimulus)
    input_manifest = json.loads((source / 'manifest.json').read_text())
    if input_manifest['refinement'] not in (2, 4):
        raise ValueError('Heart comparison traces exist only for refinements 2 and 4')
    destination.mkdir()
    mesh = destination / 'slab-point-stimulus.vtk'
    shutil.copyfile(stimulus / 'slab-point-stimulus.vtk', mesh)
    probe_points = [(x, y, z) for x in (0., 0.3, 0.6) for y in (0., 0.05, 0.1) for z in (0., 0.05, 0.1)]
    probe_text = ''.join(f'    - [{x:.17g}, {y:.17g}, {z:.17g}]\n' for x, y, z in probe_points)
    dt_ms = 0.0005 / factor
    config = (
        'problem:\n  type: monodomain\n  start_time: 0.0\n  end_time: 20.0\n'
        'geometry:\n  mesh: slab-point-stimulus.vtk\n  scale: 100.0\n'
        'output:\n  directory: ceps-output\n  prefix: br77-slab\n  format: VTK_LEGACY\n'
        '  period: 1.0\n  write_current: true\n  write_source_terms: true\n  write_global_indices: true\n'
        '  probe_points:\n' + probe_text +
        'tissue:\n  membrane_surface_ratio: 1000.0\n  membrane_capacitance: 1.0\n'
        '  intracellular_conductivity: [[2.3, 0.0, 0.0], [0.0, 0.3, 0.0], [0.0, 0.0, 0.3]]\n'
        '  extracellular_conductivity: [[2.3, 0.0, 0.0], [0.0, 0.3, 0.0], [0.0, 0.0, 0.3]]\n'
        'ionic_model:\n  name: BR77\n' + (stimulus / 'stimulus.yaml').read_text() +
        'activation_repolarization_tracking:\n  tracking_sets:\n    - threshold: -40.0\n'
        'numerics:\n  spatial_discretization: FE 1\n'
        f'  time_step: {dt_ms:.17g}\n'
        '  pde_solver: FBE\n  ionic_solver: EULER\n  use_mass_lumping: true\n'
        '  linear_solver:\n    type: CG\n    absolute_tolerance: 1.e-12\n    relative_tolerance: 1.e-12\n'
    )
    config_path = destination / 'case.yaml'
    config_path.write_text(config)
    result = {'schema': 'heart-ceps-br77-case-v1', 'ceps_expected_version': '25.07.04',
              'upstream_source_archive_sha256': '3baedc3e3b3da7fc8aee9861cb7879bbc1294834c6282258daad21956fe3670a',
              'source_vtk_sha256': sha(source / 'slab.vtk'), 'source_vtu_sha256': sha(source / 'slab.vtu'),
              'stimulus_manifest_sha256': sha(stimulus / 'manifest.json'),
              'candidate_vtk_sha256': sha(mesh), 'case_yaml_sha256': sha(config_path),
              'refinement': input_manifest['refinement'], 'time_factor': factor,
              'time_step_ms': dt_ms, 'end_time_ms': 20., 'sample_period_ms': .1,
              'probe_points_cm': probe_points, 'ceps_executed': False,
              'limitations': 'Source-informed candidate; setup, solver execution and medical validity are unverified.'}
    (destination / 'case-manifest.json').write_text(json.dumps(result, indent=2, sort_keys=True, allow_nan=False) + '\n')
    return result


if __name__ == '__main__':
    if len(sys.argv) != 5:
        raise SystemExit('usage: prepare_ceps_br77_case.py EXPORTED_SLAB PREPARED_STIMULUS NEW_CASE_DIR TIME_FACTOR')
    print(json.dumps(prepare(Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3]), int(sys.argv[4])), sort_keys=True))
