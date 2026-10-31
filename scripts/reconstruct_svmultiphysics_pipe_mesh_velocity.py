#!/usr/bin/env python3
"""Reconstruct the old-mesh P1 harmonic extension used by the pipe FSI probe."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output


def boundary_vertices(cells, tags):
    counts = Counter()
    for a, b, c, d in cells:
        for face in ((a,b,c), (a,b,d), (a,c,d), (b,c,d)):
            counts[tuple(sorted(map(int, face)))] += 1
    if any(count not in (1, 2) for count in counts.values()) or set(tags) != {'start', 'end', 'interface'}:
        raise ValueError('invalid mesh boundary')
    boundary = {face for face, count in counts.items() if count == 1}
    seen = set()
    for faces in tags.values():
        for face in faces:
            if len(face) != 3 or any(type(v) is not int for v in face):
                raise ValueError('invalid boundary face')
            key = tuple(sorted(face))
            if key not in boundary or key in seen:
                raise ValueError('invalid or duplicate boundary tag')
            seen.add(key)
    if seen != boundary:
        raise ValueError('incomplete boundary tags')
    return {v for face in boundary for v in face}


def interface_velocity(faces, fluid_count, solid_velocity, expected_faces):
    result = np.zeros((fluid_count, 3))
    assigned = np.zeros(fluid_count, dtype=bool)
    seen = set()
    for face in faces:
        nodes, solid = face['fluid_nodes'], face['solid_vertices']
        weights = np.asarray(face['weights'], dtype=float)
        if (len(nodes) != 6 or len(solid) != 3 or weights.shape != (3,3)
                or not np.isfinite(weights).all() or np.any(weights < -1e-12) or np.any(weights > 1+1e-12)
                or np.max(np.abs(weights.sum(axis=1)-1)) > 1e-12
                or any(type(v) is not int or not 0 <= v < fluid_count for v in nodes[:3])
                or any(type(v) is not int or not 0 <= v < len(solid_velocity) for v in solid)):
            raise ValueError('invalid interface map')
        key = tuple(sorted(nodes[:3]))
        if key not in expected_faces or key in seen:
            raise ValueError('invalid interface face coverage')
        seen.add(key)
        mapped = weights @ solid_velocity[solid]
        for node, value in zip(nodes[:3], mapped):
            if assigned[node] and not np.allclose(result[node], value, rtol=0., atol=1e-12):
                raise ValueError('inconsistent interface velocity')
            result[node], assigned[node] = value, True
    if seen != expected_faces:
        raise ValueError('missing interface face')
    return result


def harmonic(points, cells, fixed, prescribed, dt):
    """Independent Jacobi-preconditioned CG, with source-equivalent work gates."""
    if not np.isfinite(points).all() or not np.isfinite(prescribed).all() or not np.isfinite(dt) or dt <= 0:
        raise ValueError('invalid harmonic inputs')
    matrix = np.concatenate((np.ones((len(cells),4,1)), points[cells]), axis=2)
    determinants = np.linalg.det(matrix)
    if not np.isfinite(determinants).all() or np.any(determinants <= 0):
        raise ValueError('invalid old-mesh tetrahedron')
    gradients = np.transpose(np.linalg.inv(matrix)[:,1:,:], (0,2,1))
    stiffness = (determinants/6)[:,None,None] * np.einsum('tik,tjk->tij', gradients, gradients)
    indices = cells.reshape(-1)
    diagonal = np.bincount(indices, weights=np.diagonal(stiffness,axis1=1,axis2=2).reshape(-1), minlength=len(points))
    if np.any(~np.isfinite(diagonal)) or np.any(diagonal <= 0):
        raise ValueError('invalid harmonic diagonal')
    boundary = np.zeros(len(points), dtype=bool)
    boundary[list(fixed)] = True
    applications = 0
    def apply(x):
        nonlocal applications
        applications += len(cells)
        if applications > 100_000_000:
            raise ValueError('harmonic work limit')
        local = np.einsum('tij,tj->ti', stiffness, x[cells])
        return np.bincount(indices, weights=local.reshape(-1), minlength=len(points))
    solution = np.zeros_like(prescribed)
    rows = []
    for axis in range(3):
        x = np.where(boundary, prescribed[:,axis]*dt, 0.)
        r = np.where(boundary, 0., -apply(x))
        rhs_norm = float(np.linalg.norm(r))
        tolerance = max(1e-15, 1e-10*rhs_norm)
        z = r/diagonal
        direction = z.copy()
        rz = float(np.dot(r,z))
        iteration = 0
        while np.linalg.norm(r) > tolerance:
            if iteration >= 1000:
                raise ValueError('harmonic iteration limit')
            action = apply(direction)
            denominator = float(np.dot(direction,action))
            if not np.isfinite([rz,denominator]).all() or rz <= 0 or denominator <= 0:
                raise ValueError('harmonic solver breakdown')
            alpha = rz/denominator
            x[~boundary] += alpha*direction[~boundary]
            r[~boundary] -= alpha*action[~boundary]
            z = r/diagonal
            next_rz = float(np.dot(r,z))
            direction = z+(next_rz/rz)*direction
            rz = next_rz
            iteration += 1
        actual = np.where(boundary, 0., apply(x))
        residual = float(np.linalg.norm(actual))
        if not np.isfinite(residual) or residual > tolerance:
            raise ValueError('harmonic true residual gate')
        solution[:,axis] = x/dt
        rows.append({'iterations':iteration,'rhs_norm':rhs_norm,'true_residual_norm':residual,'tolerance':tolerance})
    return solution, rows, applications


def reconstruct(reference, cells, tags, trace):
    n = len(reference)
    if (trace.get('schema') != 'heart-svmultiphysics-pipe-fsi-probe-v1' or trace.get('completed') is not True
            or type(trace.get('step_index')) is not int or not 1 <= trace['step_index'] <= 5
            or trace.get('fluid_vertices') != n or trace.get('fluid_cells') != len(cells)
            or trace.get('dt') != 1e-4 or trace.get('source_scale') != 1.
            or trace.get('physical_units_verified') is not False or trace.get('external_solver_comparison') is not False):
        raise ValueError('unexpected trace configuration')
    points = np.asarray(trace['old_fluid_points'], dtype=float)
    solid = np.asarray(trace['old_solid_velocity'], dtype=float)
    if (points.shape != (n,3) or solid.shape != (trace['solid_vertices'],3)
            or not np.isfinite(points).all() or not np.isfinite(solid).all()
            or not np.array_equal(np.asarray(trace['fluid_reference_points']), reference)):
        raise ValueError('invalid old mesh or structural velocity')
    fixed = boundary_vertices(cells, tags)
    expected_faces = {tuple(sorted(face)) for face in tags['interface']}
    prescribed = interface_velocity(trace['interface_faces'], n, solid, expected_faces)
    velocity, rows, applications = harmonic(points, cells, fixed, prescribed, trace['dt'])
    recorded_error = None
    if 'initial_mesh_velocity' in trace:
        recorded = np.asarray(trace['initial_mesh_velocity'], dtype=float)
        if recorded.shape != velocity.shape or not np.isfinite(recorded).all():
            raise ValueError('invalid recorded initial mesh velocity')
        recorded_error = float(np.max(np.abs(recorded-velocity)))
        if recorded_error > 1e-7:
            raise ValueError('recorded and reconstructed mesh velocities differ')
    return velocity, {'checks_passed':True,'step_index':trace['step_index'],'components':rows,
                      'cell_applications':applications,'maximum_velocity':float(np.max(np.abs(velocity))),
                      'maximum_recorded_difference':recorded_error,
                      'scope':'Independent P1 harmonic reconstruction under the frozen probe boundary assumptions; not cross-solver validation.'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('fluid', type=Path)
    parser.add_argument('tags', type=Path)
    parser.add_argument('trace', type=Path)
    parser.add_argument('new_velocity', type=Path)
    parser.add_argument('new_report', type=Path)
    args = parser.parse_args()
    reference, cells = read_output(args.fluid)
    raw = args.trace.read_bytes()
    velocity, report = reconstruct(reference, cells, json.loads(args.tags.read_bytes()), json.loads(raw))
    report['schema'] = 'heart-pipe-initial-mesh-velocity-v1'
    report['trace_sha256'] = hashlib.sha256(raw).hexdigest()
    for key,path in (('fluid_sha256',args.fluid),('tags_sha256',args.tags)):
        report[key] = hashlib.sha256(path.read_bytes()).hexdigest()
    with args.new_velocity.open('x') as output:
        json.dump(velocity.tolist(), output, allow_nan=False)
    report['velocity_sha256'] = hashlib.sha256(args.new_velocity.read_bytes()).hexdigest()
    with args.new_report.open('x') as output:
        json.dump(report, output, sort_keys=True, indent=2, allow_nan=False)
        output.write('\n')


if __name__ == '__main__':
    main()
