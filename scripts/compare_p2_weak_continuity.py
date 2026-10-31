#!/usr/bin/env python3
"""Compare Rust and independent Python P2/P1 continuity row assembly."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess

import numpy as np

from audit_svmultiphysics_pipe_fsi_continuity import integrate, numbering
from audit_svmultiphysics_pipe_tetra import read_output


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('fluid', 'trace', 'solver', 'new_directory'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    reference, cells = read_output(args.fluid)
    trace = json.loads(args.trace.read_bytes())
    if (trace.get('schema') != 'heart-svmultiphysics-pipe-fsi-probe-v1'
            or trace.get('completed') is not True or trace.get('fluid_cells') != len(cells)
            or not np.array_equal(np.asarray(trace['fluid_reference_points']), reference)):
        raise ValueError('unexpected pipe trace or mesh')
    points = np.asarray(trace['endpoint_fluid_points'], dtype=float)
    velocity = np.asarray(trace['fluid_velocity'], dtype=float)
    nodes, count = numbering(cells, len(reference))
    if (points.shape != reference.shape or velocity.shape != (count, 3)
            or not np.isfinite(points).all() or not np.isfinite(velocity).all()):
        raise ValueError('invalid endpoint fields')
    weak, scale = integrate(points, cells, nodes, velocity)
    args.new_directory.mkdir()
    source, output = args.new_directory/'input.json', args.new_directory/'rust-output.json'
    with source.open('x') as stream:
        json.dump({'points':points.tolist(), 'cells':cells.tolist(), 'velocity':velocity.tolist()}, stream, allow_nan=False)
    subprocess.run([str(args.solver.resolve()), str(source), str(output)], check=True, timeout=120)
    result = json.loads(output.read_bytes())
    rust_rows, rust_scales = np.asarray(result['rows']), np.asarray(result['scales'])
    if rust_rows.shape != weak.shape or rust_scales.shape != scale.shape:
        raise ValueError('invalid solver row count')
    row_difference = float(np.max(np.abs(weak-rust_rows)))
    scale_difference = float(np.max(np.abs(scale-rust_scales)))
    if not np.isfinite([row_difference, scale_difference]).all() or max(row_difference, scale_difference) > 1e-12:
        raise ValueError('continuity implementations differ')
    report = {'schema':'heart-p2-continuity-comparison-v1', 'checks_passed':True,
              'rows_compared':len(weak), 'maximum_residual_difference':row_difference,
              'maximum_scale_difference':scale_difference, 'absolute_difference_limit':1e-12,
              'scope':'Rust and independent Python analytic assembly on the same recorded fields; not physical or clinical validation.'}
    for key, path in (('fluid_sha256', args.fluid), ('trace_sha256', args.trace), ('binary_sha256', args.solver),
                      ('input_sha256', source), ('solver_output_sha256', output)):
        report[key] = digest(path)
    with (args.new_directory/'report.json').open('x') as stream:
        json.dump(report, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')


if __name__ == '__main__':
    main()
