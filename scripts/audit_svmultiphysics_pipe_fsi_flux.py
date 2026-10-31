#!/usr/bin/env python3
"""Check the P2 boundary flux of a recorded moving-mesh pipe step."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output


def audit(reference, cells, tags, trace):
    if (trace.get('schema') != 'heart-svmultiphysics-pipe-fsi-probe-v1'
            or trace.get('completed') is not True
            or trace.get('external_solver_comparison') is not False
            or trace.get('physical_units_verified') is not False
            or type(trace.get('step_index')) is not int or not 1 <= trace['step_index'] <= 5
            or trace.get('fluid_vertices') != len(reference) or trace.get('fluid_cells') != len(cells)
            or not np.array_equal(np.asarray(trace['fluid_reference_points']), reference)):
        raise ValueError('unexpected trace or reference mesh')
    points = np.asarray(trace['endpoint_fluid_points'], dtype=float)
    if points.shape != reference.shape or not np.isfinite(points).all():
        raise ValueError('invalid endpoint mesh')
    det = np.linalg.det(points[cells[:, 1:]] - points[cells[:, :1]])
    if not np.isfinite(det).all() or np.any(det <= 0):
        raise ValueError('invalid endpoint tetrahedron')

    # Reconstruct the solver's first-encountered P2 edge numbering from cells.
    edges, counts, opposites = {}, Counter(), {}
    for a, b, c, d in cells:
        for i, j in ((a, b), (a, c), (a, d), (b, c), (b, d), (c, d)):
            key = tuple(sorted((int(i), int(j))))
            if key not in edges:
                edges[key] = len(reference) + len(edges)
        for face, other in (((a, b, c), d), ((a, b, d), c), ((a, c, d), b), ((b, c, d), a)):
            key = tuple(sorted(map(int, face)))
            counts[key] += 1
            opposites[key] = int(other)
    if any(n not in (1, 2) for n in counts.values()):
        raise ValueError('nonmanifold mesh')
    boundary = {face for face, n in counts.items() if n == 1}
    if set(tags) != {'start', 'end', 'interface'}:
        raise ValueError('unexpected boundary tags')
    velocity = np.asarray(trace['fluid_velocity'], dtype=float)
    if (velocity.shape != (len(reference) + len(edges), 3)
            or trace.get('fluid_nodes') != len(velocity) or not np.isfinite(velocity).all()):
        raise ValueError('invalid velocity field')
    seen, fluxes, abs_flux = set(), {}, 0.0
    for name, faces in tags.items():
        total = 0.0
        for face in faces:
            if len(face) != 3 or any(type(i) is not int for i in face):
                raise ValueError('invalid boundary face')
            a, b, c = face
            key = tuple(sorted(face))
            if key not in boundary or key in seen:
                raise ValueError('missing or duplicate boundary face')
            seen.add(key)
            area_normal = np.cross(points[b] - points[a], points[c] - points[a]) / 2
            if np.dot(area_normal, points[opposites[key]] - points[a]) >= 0:
                raise ValueError('inward or degenerate boundary face')
            ids = [edges[tuple(sorted(e))] for e in ((a, b), (a, c), (b, c))]
            q = float(np.dot(velocity[ids].sum(axis=0), area_normal) / 3)
            total += q
            abs_flux += abs(q)
        fluxes[name] = total
    if seen != boundary or not np.isfinite(abs_flux):
        raise ValueError('incomplete boundary or nonfinite flux')
    net = sum(fluxes.values())
    tolerance = 1e-7 + 1e-6 * abs_flux
    if not np.isfinite(net) or abs(net) > tolerance:
        raise ValueError('boundary flux gate failed')
    return {'step_index': trace['step_index'], 'velocity_nodes': len(velocity),
            'flux_by_boundary': fluxes, 'absolute_face_flux_sum': abs_flux,
            'net_flux': net, 'net_flux_tolerance': tolerance, 'checks_passed': True,
            'scope': 'P2 boundary flux on recorded endpoint mesh; fluid momentum equations not reassembled',
            'cross_solver_comparison': False, 'scientific_acceptance': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fluid', type=Path)
    parser.add_argument('tags', type=Path)
    parser.add_argument('trace', type=Path)
    parser.add_argument('new_report', type=Path)
    args = parser.parse_args()
    points, cells = read_output(args.fluid)
    report = audit(points, cells, json.loads(args.tags.read_bytes()), json.loads(args.trace.read_bytes()))
    report['schema'] = 'heart-svmultiphysics-pipe-fsi-flux-audit-v1'
    for name, path in (('fluid_sha256', args.fluid), ('tags_sha256', args.tags), ('trace_sha256', args.trace)):
        report[name] = hashlib.sha256(path.read_bytes()).hexdigest()
    with args.new_report.open('x') as output:
        json.dump(report, output, indent=2, sort_keys=True, allow_nan=False)
        output.write('\n')


if __name__ == '__main__':
    main()
