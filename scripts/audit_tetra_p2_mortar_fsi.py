#!/usr/bin/env python3
"""Independent exact-overlap and fluid-momentum audit of the synthetic 3/2 FSI trace."""
import json
import math
import sys
from fractions import Fraction as F
from pathlib import Path

import numpy as np
from audit_tetra_p2_duct import edge_map
from audit_tetra_p2_reaction import integrate


def sub(a, b):
    return (a[0] - b[0], a[1] - b[1])


def cross(a, b):
    return a[0] * b[1] - a[1] * b[0]


def signed(a, b, c):
    return cross(sub(b, a), sub(c, a))


def clip(subject, triangle):
    polygon = list(subject)
    orientation = 1 if signed(*triangle) > 0 else -1
    for a, b in zip(triangle, triangle[1:] + triangle[:1]):
        if not polygon:
            break
        def side(point):
            return orientation * cross(sub(b, a), sub(point, a))
        result = []
        previous = polygon[-1]
        dp = side(previous)
        for current in polygon:
            dc = side(current)
            if (dp >= 0) != (dc >= 0):
                t = dp / (dp - dc)
                result.append((previous[0] + t * (current[0] - previous[0]),
                               previous[1] + t * (current[1] - previous[1])))
            if dc >= 0:
                result.append(current)
            previous, dp = current, dc
        polygon = result
    return polygon


def bary(point, triangle):
    a, b, c = triangle
    den = signed(a, b, c)
    u = signed(point, b, c) / den
    v = signed(a, point, c) / den
    return [u, v, 1 - u - v]


def rational_point(p):
    if abs(p[2]) > 1e-12:
        raise ValueError('fixture interface is not in the reference xy plane')
    result = tuple(F(float(x)).limit_denominator(96) for x in p[:2])
    if max(abs(float(a) - b) for a, b in zip(result, p[:2])) > 1e-12:
        raise ValueError('reference coordinate is not the expected rational grid')
    return result


def audit(path):
    d = json.loads(Path(path).read_text())
    if (d['fluid_mode'] != 'stokes' or d['time_scheme'] != 'backward_euler'
            or d['viscous_form'] != 'vector_laplacian'
            or np.any(np.asarray(d['external_solid_force_n']) != 0)):
        raise ValueError('unsupported fluid mode or external solid load')
    fv, sv = d['fluid_reference_vertices'], d['solid_reference_vertices']
    ff, sf = d['fluid_reference_faces'], d['solid_reference_faces']
    fluid_faces, solid_faces = d['fluid_interface_faces'], d['solid_interface_faces']
    if (len(fluid_faces), len(solid_faces)) != (18, 8):
        raise ValueError('unexpected fixture patches')
    vertices = sorted({v for face in fluid_faces for v in ff[face]['vertices']})
    index = {v: i for i, v in enumerate(vertices)}
    ft = [[rational_point(fv[v]) for v in ff[face]['vertices']] for face in fluid_faces]
    st = [[rational_point(sv[v]) for v in sf[face]['vertices']] for face in solid_faces]
    mass = [[F(0) for _ in vertices] for _ in vertices]
    coupling = [[F(0) for _ in sv] for _ in vertices]
    fluid_covered = [F(0) for _ in ft]
    solid_covered = [F(0) for _ in st]
    current_f = np.asarray(d['fluid_current_vertices'])
    current_s = np.asarray(d['solid_current_vertices'])
    maximum_gap = 0.
    for i, (face, triangle) in enumerate(zip(fluid_faces, ft)):
        ids = ff[face]['vertices']
        area = abs(signed(*triangle)) / 2
        for a in range(3):
            for b in range(3):
                mass[index[ids[a]]][index[ids[b]]] += area * (2 if a == b else 1) / 12
        for j, (solid_face, other) in enumerate(zip(solid_faces, st)):
            polygon = clip(triangle, other)
            if len(polygon) < 3:
                continue
            for k in range(1, len(polygon)-1):
                piece = [polygon[0], polygon[k], polygon[k+1]]
                piece_area = abs(signed(*piece)) / 2
                if not piece_area:
                    continue
                fluid_covered[i] += piece_area
                solid_covered[j] += piece_area
                fw = [bary(point, triangle) for point in piece]
                sw = [bary(point, other) for point in piece]
                solid_ids = sf[solid_face]['vertices']
                for q in range(3):
                    fp = np.asarray([float(x) for x in fw[q]]) @ current_f[ids]
                    sp = np.asarray([float(x) for x in sw[q]]) @ current_s[solid_ids]
                    maximum_gap = max(maximum_gap, float(np.linalg.norm(fp - sp)))
                for a, fv_id in enumerate(ids):
                    f_values = [weights[a] for weights in fw]
                    for b, sv_id in enumerate(solid_ids):
                        s_values = [weights[b] for weights in sw]
                        value = piece_area * (sum(f_values)*sum(s_values)
                                              + sum(x*y for x, y in zip(f_values, s_values))) / 12
                        coupling[index[fv_id]][sv_id] += value
    if any(got != abs(signed(*tri))/2 for got, tri in zip(fluid_covered, ft)) or any(
            got != abs(signed(*tri))/2 for got, tri in zip(solid_covered, st)):
        raise ValueError('exact overlap coverage failed')
    matrix = np.asarray([[float(x) for x in row] for row in mass])
    coupling = np.asarray([[float(x) for x in row] for row in coupling])
    residual = np.asarray(d['stage_momentum_residual_n'])
    condensed = np.asarray([-residual[v] for v in vertices])
    edges = {}
    fixed = set(d['fluid_boundary_nodes'])
    if not set(vertices).issubset(fixed):
        raise ValueError('unconstrained interface vertex')
    for nodes in d['fluid_interface_face_nodes']:
        for node, (a, b) in zip(nodes[3:], ((0, 1), (0, 2), (1, 2))):
            pair = tuple(sorted((nodes[a], nodes[b])))
            if node in edges and edges[node] != pair:
                raise ValueError('inconsistent P2 edge')
            edges[node] = pair
    for node, (a, b) in edges.items():
        if node not in fixed:
            raise ValueError('unconstrained interface edge')
        condensed[index[a]] -= residual[node] / 2
        condensed[index[b]] -= residual[node] / 2
    independent_force = coupling.T @ np.linalg.solve(matrix, condensed)
    force_error = float(np.max(np.abs(independent_force - np.asarray(d['solid_force_n']))))
    projected_velocity = np.linalg.solve(matrix, coupling @ np.asarray(d['solid_velocity_m_s']))
    mesh_velocity = np.asarray(d['mesh_vertex_velocity_m_s'])
    velocity_error = float(np.max(np.abs(projected_velocity - mesh_velocity[vertices])))
    power_difference = float(np.sum(independent_force * np.asarray(d['solid_velocity_m_s']))
                             - np.sum(condensed * mesh_velocity[vertices]))
    faces = d['fluid_current_faces']
    cells, nodes = np.asarray(d['fluid_cells']), np.asarray(d['fluid_cell_nodes'])
    edge_indices = edge_map(cells, nodes)
    p2_mesh_velocity = np.full_like(np.asarray(d['fluid_velocity_m_s']), np.nan)
    p2_mesh_velocity[:len(mesh_velocity)] = mesh_velocity
    for (a, b), node in edge_indices.items():
        p2_mesh_velocity[node] = (mesh_velocity[a] + mesh_velocity[b]) / 2
    if not np.isfinite(p2_mesh_velocity).all():
        raise ValueError('incomplete P2 mesh velocity')
    if not np.array_equal(np.asarray(d['fluid_velocity_m_s']), np.asarray(d['stage_velocity_m_s'])):
        raise ValueError('stage velocity does not match backward-Euler endpoint')
    data = {'vertices': current_f, 'cells': cells, 'cell_nodes': nodes,
            'velocity': d['fluid_velocity_m_s'], 'initial_velocity': d['old_fluid_velocity_m_s'],
            'mesh_velocity': p2_mesh_velocity, 'body_force': d['fluid_body_force_n_m3'],
            'pressure': d['stage_pressure_pa'], 'rho': d['rho'], 'mu': d['mu'], 'dt': d['dt_s'],
            'boundary_faces': faces, 'traction_faces': d['port_faces'],
            'traction': [-d['port_pressure_pa'] * np.asarray(faces[i]['normal']) for i in d['port_faces']]}
    reconstructed, _ = integrate(data, 8, mode='stokes')
    coarse, _ = integrate(data, 6, mode='stokes')
    momentum_error = float(np.max(np.abs(reconstructed - residual)))
    quadrature_error = float(np.max(np.abs(reconstructed - coarse)))
    gap_error = abs(maximum_gap - d['geometry_gap_m'])
    if force_error > 1e-10 or momentum_error > 1e-10 or quadrature_error > 1e-10 or gap_error > 1e-12:
        raise ValueError('independent reconstruction mismatch')
    if velocity_error > 1e-8 or abs(power_difference) > 1e-8:
        raise ValueError('accepted interface velocity or power mismatch')
    return {'checks_passed': True, 'exact_fluid_patch_area': str(sum(fluid_covered)),
            'exact_solid_patch_area': str(sum(solid_covered)), 'fluid_interface_vertices': len(vertices),
            'maximum_force_error_n': force_error, 'maximum_momentum_reconstruction_error_n': momentum_error,
            'maximum_quadrature_difference_n': quadrature_error, 'maximum_gap_m': maximum_gap,
            'gap_difference_m': gap_error, 'maximum_endpoint_velocity_mismatch_m_s': velocity_error,
            'accepted_endpoint_power_difference_w': power_difference,
            'scope': 'One synthetic backward-Euler crossing-mesh trial. Exact rational reference overlap and independent floating-point solves; not full-cycle, anatomical or clinical validation.'}


if __name__ == '__main__':
    result = audit(sys.argv[1])
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('independent crossing FSI audit passed')
