#!/usr/bin/env python3
"""Audit every P1 weak-continuity row of a recorded converted-pipe step."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output
from reconstruct_svmultiphysics_pipe_mesh_velocity import boundary_vertices

EDGES = ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))
ABSOLUTE_TOLERANCE = 1e-10
RELATIVE_TOLERANCE = 1e-7


class ContinuityFailure(ValueError):
    def __init__(self, message, diagnostics):
        super().__init__(message)
        self.diagnostics = diagnostics


def numbering(cells, vertex_count):
    edges = {}
    nodes = np.empty((len(cells), 10), dtype=np.int64)
    nodes[:, :4] = cells
    for i, cell in enumerate(cells):
        for j, (a, b) in enumerate(EDGES):
            key = tuple(sorted((int(cell[a]), int(cell[b]))))
            if key not in edges:
                edges[key] = vertex_count + len(edges)
            nodes[i, 4+j] = edges[key]
    return nodes, vertex_count + len(edges)


def integrate(points, cells, nodes, velocity):
    """Use exact tetrahedral barycentric moments, without numerical quadrature."""
    matrix = np.concatenate((np.ones((len(cells), 4, 1)), points[cells]), axis=2)
    determinants = np.linalg.det(matrix)
    if not np.isfinite(determinants).all() or np.any(determinants <= 0):
        raise ValueError('nonpositive tetrahedron')
    gradients = np.transpose(np.linalg.inv(matrix)[:, 1:, :], (0, 2, 1))
    volume = determinants / 6
    local_velocity = velocity[nodes]
    weak = np.zeros(len(points))
    scale = np.zeros(len(points))
    for row in range(4):
        terms = []
        for vertex in range(4):
            moment = volume * ((1 + (row == vertex)) / 5 - 1 / 4)
            terms.append(moment * np.einsum('ij,ij->i', local_velocity[:, vertex], gradients[:, vertex]))
        for edge, (a, b) in enumerate(EDGES):
            u = local_velocity[:, 4+edge]
            terms.append(volume * (1 + (row == a)) / 5 * np.einsum('ij,ij->i', u, gradients[:, b]))
            terms.append(volume * (1 + (row == b)) / 5 * np.einsum('ij,ij->i', u, gradients[:, a]))
        terms = np.asarray(terms)
        np.add.at(weak, cells[:, row], terms.sum(axis=0))
        np.add.at(scale, cells[:, row], np.abs(terms).sum(axis=0))
    if not np.isfinite(weak).all() or not np.isfinite(scale).all():
        raise ValueError('nonfinite continuity integral')
    return weak, scale


def check(weak, scale):
    if (weak.shape != scale.shape or not np.isfinite(weak).all() or not np.isfinite(scale).all()
            or np.any(scale < 0)):
        raise ValueError('invalid continuity residual')
    limits = ABSOLUTE_TOLERANCE + RELATIVE_TOLERANCE * scale
    ratios = np.abs(weak) / limits
    worst = int(np.argmax(ratios))
    diagnostics = {'maximum_weak_divergence':float(np.max(np.abs(weak))),
                   'maximum_row_limit_ratio':float(ratios[worst]), 'worst_pressure_node':worst,
                   'worst_row_residual':float(weak[worst]), 'worst_row_scale':float(scale[worst]),
                   'worst_row_limit':float(limits[worst]), 'failed_row_count':int(np.count_nonzero(ratios > 1))}
    if diagnostics['failed_row_count']:
        raise ContinuityFailure(f'weak continuity gate failed at pressure node {worst}', diagnostics)
    return diagnostics


def audit(reference, cells, tags, trace):
    fixed = trace.get('schema') == 'heart-svmultiphysics-pipe-fluid-probe-v1'
    if trace.get('physical_units_verified') is not False or trace.get('external_solver_comparison') is not False:
        raise ValueError('unexpected trace scope')
    if fixed:
        mode = trace.get('mode')
        if (mode not in ('step', 'step_tight', 'step_continuity') or trace.get('coupled_fsi') is not False
                or trace.get('fluid_vertices') != len(reference) or trace.get('fluid_tetrahedra') != len(cells)
                or trace.get('source_coordinate_scale_for_probe') != 1.
                or trace.get('port_start_pressure') != 50_000. or trace.get('port_end_pressure') != 0.
                or trace.get('step', {}).get('dt') != 1e-4):
            raise ValueError('unexpected fixed-wall trace or mesh')
        if mode != 'step' and (trace.get('fluid_sparse_relative_tolerance') != 1e-11
                or trace.get('weak_continuity_enabled') is not (mode == 'step_continuity')
                or trace.get('weak_continuity_absolute') != 1e-10
                or trace.get('weak_continuity_relative') != 1e-7):
            raise ValueError('unexpected fixed-wall continuity configuration')
        points, velocity = reference, np.asarray(trace['step']['velocity'], dtype=float)
        recorded_count = trace.get('velocity_nodes')
    else:
        if (trace.get('schema') != 'heart-svmultiphysics-pipe-fsi-probe-v1'
                or trace.get('completed') is not True or trace.get('fluid_vertices') != len(reference)
                or trace.get('fluid_cells') != len(cells)
                or not np.array_equal(np.asarray(trace['fluid_reference_points']), reference)):
            raise ValueError('unexpected trace or mesh')
        points = np.asarray(trace['endpoint_fluid_points'], dtype=float)
        velocity = np.asarray(trace['fluid_velocity'], dtype=float)
        recorded_count = trace.get('fluid_nodes')
    boundary_vertices(cells, tags)
    nodes, count = numbering(cells, len(reference))
    if (recorded_count != count or points.shape != reference.shape
            or velocity.shape != (count, 3) or not np.isfinite(points).all()
            or not np.isfinite(velocity).all()):
        raise ValueError('invalid endpoint mesh or velocity')
    weak, scale = integrate(points, cells, nodes, velocity)
    report = {'pressure_rows_checked':len(weak), 'absolute_tolerance':ABSOLUTE_TOLERANCE,
              'relative_tolerance':RELATIVE_TOLERANCE,
              'fixed_wall':fixed,
              'scope':'Analytic P2/P1 weak continuity on every pressure row with a termwise assembled scale; not momentum, coupled convergence, cross-solver or clinical validation.'}
    try:
        report.update(checks_passed=True, **check(weak, scale))
    except ContinuityFailure as error:
        report.update(checks_passed=False, error=str(error), **error.diagnostics)
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ('fluid', 'tags', 'trace', 'new_report'):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    reference, cells = read_output(args.fluid)
    report = audit(reference, cells, json.loads(args.tags.read_bytes()), json.loads(args.trace.read_bytes()))
    report['schema'] = 'heart-pipe-fsi-continuity-audit-v1'
    for key, path in (('fluid_sha256', args.fluid), ('tags_sha256', args.tags), ('trace_sha256', args.trace)):
        report[key] = hashlib.sha256(path.read_bytes()).hexdigest()
    with args.new_report.open('x') as output:
        json.dump(report, output, sort_keys=True, indent=2, allow_nan=False)
        output.write('\n')
    if not report['checks_passed']:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
