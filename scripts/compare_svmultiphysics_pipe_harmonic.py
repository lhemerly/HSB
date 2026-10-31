#!/usr/bin/env python3
"""Compare independent reconstruction with Heart's harmonic extension."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output
from reconstruct_svmultiphysics_pipe_mesh_velocity import interface_velocity, reconstruct


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('fluid', 'tags', 'trace', 'solver', 'new_directory'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    reference, cells = read_output(args.fluid)
    tags = json.loads(args.tags.read_bytes())
    trace = json.loads(args.trace.read_bytes())
    velocity, reconstruction = reconstruct(reference, cells, tags, trace)
    prescribed = interface_velocity(trace['interface_faces'], len(reference),
                                    np.asarray(trace['old_solid_velocity'], dtype=float),
                                    {tuple(sorted(face)) for face in tags['interface']})
    payload = {'points': trace['old_fluid_points'], 'cells': cells.tolist(),
               'boundary_displacement': (prescribed * trace['dt']).tolist()}
    args.new_directory.mkdir()
    solver_input = args.new_directory / 'input.json'
    solver_output = args.new_directory / 'output.json'
    with solver_input.open('x') as output:
        json.dump(payload, output, allow_nan=False)
    subprocess.run([str(args.solver.resolve()), str(solver_input), str(solver_output)],
                   check=True, timeout=120)
    recorded = json.loads(solver_output.read_bytes())
    solver_velocity = np.asarray(recorded['displacement'], dtype=float) / trace['dt']
    if solver_velocity.shape != velocity.shape or not np.isfinite(solver_velocity).all():
        raise ValueError('invalid solver displacement')
    difference = float(np.max(np.abs(solver_velocity-velocity)))
    if difference > 1e-7:
        raise ValueError('harmonic extension differs from solver')
    report = {'schema':'heart-pipe-harmonic-comparison-v1', 'checks_passed':True,
              'maximum_velocity_difference':difference, 'maximum_velocity':float(np.max(np.abs(velocity))),
              'tolerance':1e-7, 'solver_iterations':recorded['iterations'],
              'solver_residual_norm':recorded['residual_norm'], 'reconstruction':reconstruction,
              'scope':'Same boundary displacement supplied to Heart and independent extension on the recorded old mesh; interface mapping and actual recorded solver velocity are not independently compared.'}
    for key, path in (('fluid_sha256', args.fluid), ('tags_sha256', args.tags), ('trace_sha256', args.trace),
                      ('solver_sha256', args.solver), ('solver_input_sha256', solver_input), ('solver_output_sha256', solver_output)):
        report[key] = sha(path)
    with (args.new_directory / 'report.json').open('x') as output:
        json.dump(report, output, sort_keys=True, indent=2, allow_nan=False)
        output.write('\n')


if __name__ == '__main__':
    main()
