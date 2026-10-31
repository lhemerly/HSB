#!/usr/bin/env python3
"""Audit momentum using reconstructed mesh motion for the frozen pipe probe."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output
from audit_svmultiphysics_pipe_fsi_momentum import audit
from reconstruct_svmultiphysics_pipe_mesh_velocity import reconstruct


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('fluid', 'tags', 'trace', 'new_report'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    reference, cells = read_output(args.fluid)
    tags, trace = json.loads(args.tags.read_bytes()), json.loads(args.trace.read_bytes())
    if trace.get('step_index', 0) < 2 or 'initial_mesh_velocity' in trace or 'endpoint_mesh_velocity' in trace:
        raise ValueError('expected a later frozen probe trace without recorded mesh velocities')
    initial, reconstruction = reconstruct(reference, cells, tags, trace)
    old = np.asarray(trace['old_fluid_points'], dtype=float)
    endpoint = np.asarray(trace['endpoint_fluid_points'], dtype=float)
    trace['initial_mesh_velocity'] = initial.tolist()
    trace['endpoint_mesh_velocity'] = (2*(endpoint-old)/trace['dt']-initial).tolist()
    report = audit(reference, cells, tags, trace)
    report['schema'] = 'heart-pipe-reconstructed-momentum-audit-v1'
    report['mesh_velocity_source'] = 'independent harmonic reconstruction under frozen probe boundary assumptions'
    report['reconstruction'] = reconstruction
    report['scope'] += ' Mesh velocity is reconstructed, not recorded; no coupled convergence claim.'
    for key, path in (('fluid_sha256', args.fluid), ('tags_sha256', args.tags), ('trace_sha256', args.trace)):
        report[key] = hashlib.sha256(path.read_bytes()).hexdigest()
    with args.new_report.open('x') as output:
        json.dump(report, output, sort_keys=True, indent=2, allow_nan=False)
        output.write('\n')


if __name__ == '__main__':
    main()
