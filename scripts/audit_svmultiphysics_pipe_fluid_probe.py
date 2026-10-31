#!/usr/bin/env python3
"""Reconstruct fixed-wall P2 port fluxes from the recorded one-step field."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('fluid', type=Path)
    parser.add_argument('tags', type=Path)
    parser.add_argument('result', type=Path)
    parser.add_argument('new_audit', type=Path)
    args = parser.parse_args()
    points, cells = read_output(args.fluid)
    tags = json.loads(args.tags.read_text())
    raw = args.result.read_bytes()
    result = json.loads(raw)
    mode = result.get('mode')
    if (result.get('schema') != 'heart-svmultiphysics-pipe-fluid-probe-v1'
            or mode not in ('step', 'step_tight', 'step_continuity') or result.get('coupled_fsi') is not False
            or result.get('physical_units_verified') is not False):
        raise ValueError('unexpected probe scope')
    if mode != 'step' and (result.get('fluid_sparse_relative_tolerance') != 1e-11
            or result.get('weak_continuity_enabled') is not (mode == 'step_continuity')
            or result.get('weak_continuity_absolute') != 1e-10
            or result.get('weak_continuity_relative') != 1e-7):
        raise ValueError('unexpected probe continuity configuration')
    # Model::new assigns each edge node when its first incident cell is read.
    edges = {}
    for cell in cells:
        for i, j in ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)):
            key = tuple(sorted((int(cell[i]), int(cell[j]))))
            if key not in edges:
                edges[key] = len(points) + len(edges)
    step = result['step']
    velocity = np.asarray(step['velocity'], dtype=float)
    pressure = np.asarray(step['pressure'], dtype=float)
    if (velocity.shape != (len(points) + len(edges), 3) or pressure.shape != (len(points),)
            or not np.isfinite(velocity).all() or not np.isfinite(pressure).all()
            or result['velocity_nodes'] != len(velocity) or result['fluid_vertices'] != len(points)
            or result['fluid_tetrahedra'] != len(cells)):
        raise ValueError('field size or finiteness')
    flows = []
    for name in ('start', 'end'):
        flow = 0.0
        for face in tags[name]:
            a, b, c = map(int, face)
            area_normal = np.cross(points[b] - points[a], points[c] - points[a]) * 0.5
            nodes = [edges[tuple(sorted(e))] for e in ((a, b), (a, c), (b, c))]
            flow += float(np.dot(velocity[nodes].sum(axis=0), area_normal) / 3.)
        flows.append(flow)
    wall_nodes = set()
    for face in tags['interface']:
        a, b, c = map(int, face)
        wall_nodes.update((a, b, c))
        wall_nodes.update(edges[tuple(sorted(e))] for e in ((a, b), (a, c), (b, c)))
    wall_error = float(np.max(np.abs(velocity[sorted(wall_nodes)])))
    maximum_velocity = float(np.max(np.abs(velocity)))
    flow_error = max(abs(flows[0] - step['inlet_flux']), abs(flows[1] - step['outlet_flux']))
    net_flow = abs(sum(flows))
    threshold = 1e-7 + 1e-6 * sum(map(abs, flows))
    if (maximum_velocity <= 1e-12 or wall_error > 1e-10 or flow_error > 1e-8
            or net_flow > threshold or step['algebraic_residual'] > 1e-8
            or abs(maximum_velocity - step['maximum_velocity']) > 1e-10):
        raise ValueError('probe field or flux gate failed')
    audit = {'schema': 'heart-svmultiphysics-pipe-fluid-probe-audit-v1',
             'result_sha256': hashlib.sha256(raw).hexdigest(),
             'fluid_sha256': hashlib.sha256(args.fluid.read_bytes()).hexdigest(),
             'tags_sha256': hashlib.sha256(args.tags.read_bytes()).hexdigest(),
             'velocity_nodes': len(velocity), 'pressure_nodes': len(pressure),
             'wall_velocity_maximum': wall_error, 'maximum_velocity': maximum_velocity,
             'inlet_flux': flows[0], 'outlet_flux': flows[1],
             'maximum_reported_flux_error': flow_error, 'absolute_net_flux': net_flow,
             'net_flux_threshold': threshold, 'checks_passed': True,
             'cross_solver_comparison': False, 'scientific_acceptance': False}
    with args.new_audit.open('x') as out:
        json.dump(audit, out, indent=2, sort_keys=True, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
