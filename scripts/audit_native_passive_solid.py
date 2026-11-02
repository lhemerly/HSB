#!/usr/bin/env python3
"""Independent finite-strain P1 neo-Hookean/ST91 audit; development only.

Reassembles first Piola stress, nodal forces and current-surface follower loads
using NumPy, without Heart or native solver assembly. No clinical acceptance.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from audit_native_solid_patch import source_mesh, load, sha
from vtk_inline_reference import InlineVtk


def geometry(points, cells):
    xyz = points[cells]
    dm = np.transpose(xyz[:, 1:] - xyz[:, :1], (0, 2, 1))
    inverse = np.linalg.inv(dm)
    gradients = np.concatenate([-inverse.sum(axis=1)[:, None, :], inverse], axis=1)
    volumes = np.abs(np.linalg.det(dm)) / 6
    assert np.isfinite(volumes).all() and np.all(volumes > 0)
    return gradients, volumes


def response(f, modulus, poisson):
    jacobian = np.linalg.det(f)
    assert np.isfinite(f).all() and np.isfinite(jacobian).all() and np.all(jacobian > 0)
    mu = modulus / (2 * (1 + poisson))
    bulk = modulus / (3 * (1 - 2 * poisson))
    inverse_transpose = np.linalg.inv(f).transpose(0, 2, 1)
    i1 = np.einsum('eij,eij->e', f, f)
    factor = jacobian ** (-2 / 3)
    # Derivative of W = mu/2*(J^(-2/3)*tr(F'F)-3)
    #                 + bulk/4*(J^2-1-2*log(J)).
    piola = mu * factor[:, None, None] * (f - (i1 / 3)[:, None, None] * inverse_transpose)
    piola += (bulk / 2 * (jacobian * jacobian - 1))[:, None, None] * inverse_transpose
    logj = np.log(jacobian)
    energy = mu / 2 * (factor * i1 - 3) + bulk / 4 * (np.expm1(2 * logj) - 2 * logj)
    roundoff = 256 * np.finfo(float).eps * modulus * np.maximum.reduce([
        np.ones_like(i1), factor * i1, jacobian * jacobian, np.abs(logj)])
    assert np.isfinite(piola).all() and np.isfinite(energy).all()
    assert np.all(energy >= -roundoff), 'negative stored energy beyond roundoff'
    return piola, energy, jacobian


def exterior(points, cells):
    local = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])
    all_faces = np.sort(cells[:, local].reshape(-1, 3), axis=1)
    faces, first, count = np.unique(all_faces, axis=0, return_index=True, return_counts=True)
    assert np.all((count == 1) | (count == 2))
    return {tuple(f): int(c) for f, c in zip(faces[count == 1], first[count == 1] // 4)}


def boundaries(points, cells, case, keys, allow_unloaded=False):
    fixed = np.zeros_like(points, dtype=bool)
    loads, assigned = [], set()
    for group in case['boundaries']:
        faces = np.array(group['faces'], dtype=np.int64)
        assert faces.ndim == 2 and faces.shape[1] == 3 and len(faces)
        owners = []
        for face in faces:
            key = tuple(sorted(face))
            assert key in keys and key not in assigned
            assigned.add(key)
            owners.append(keys[key])
        if group['type'] == 'zero_displacement':
            assert len(group['directions']) == 3 and any(group['directions'])
            for axis, enabled in enumerate(group['directions']):
                if enabled:
                    fixed[np.unique(faces), axis] = True
        else:
            assert group['type'] == 'follower_pressure'
            pressure = group['pressure_pa']
            assert np.isfinite(pressure) and pressure != 0
            xyz = points[faces]
            area = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]) / 2
            inward = np.einsum('fi,fi->f', area, points[cells[owners]].mean(1) - xyz.mean(1)) > 0
            orientation = np.where(inward, -1., 1.)
            loads.append((faces, orientation, pressure))
    assert (loads or allow_unloaded) and np.any(fixed) and np.any(~fixed)
    return fixed, loads


def evaluate(points, cells, u, gradients, volumes, fixed, loads, modulus, poisson):
    f = np.eye(3) + np.einsum('eai,eaj->eij', u[cells], gradients)
    piola, energy, jacobian = response(f, modulus, poisson)
    nodal = volumes[:, None, None] * np.einsum('eij,eaj->eai', piola, gradients)
    internal = np.zeros_like(points)
    np.add.at(internal, cells.ravel(), nodal.reshape(-1, 3))
    external = np.zeros_like(points)
    current = points + u
    for faces, orientation, pressure in loads:
        xyz = current[faces]
        area = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]) / 2
        area *= orientation[:, None]
        np.add.at(external, faces.ravel(), np.repeat(-pressure * area / 3, 3, axis=0))
    residual = internal - external
    reactions = np.where(fixed, residual, 0.)
    result = {
        'force_scale_n': float(np.linalg.norm(external)),
        'free_residual_l2_n': float(np.linalg.norm(residual[~fixed])),
        'reaction_force_error_n': float(np.linalg.norm(reactions.sum(0) + external.sum(0))),
        'maximum_constraint_error_m': float(np.max(np.abs(u[fixed]))),
        'minimum_deformed_relative_jacobian': float(jacobian.min()),
        'maximum_deformed_relative_jacobian': float(jacobian.max()),
        'stored_elastic_energy_j': float(np.sum(volumes * energy)),
        'maximum_displacement_m': float(np.linalg.norm(u, axis=1).max()),
    }
    assert np.isfinite(list(result.values())).all()
    return result


def audit(run, protocol):
    assert protocol['schema'] == 'heart-native-passive-solid-audit-protocol-v1'
    record = load(run / 'execution.json')
    case = load(run / 'case.json', maximum_bytes=100_000_000)
    assert case['schema'] == 'heart-native-neo-hookean-solid-case-v1'
    assert case['coordinate_units'] == 'm' and record['status'] == 'completed_unvalidated'
    assert record['constitutive_model'] == 'neo_hookean_st91'
    assert sha((run / 'case.json').read_bytes()) == record['case_sha256']
    raw = (run / 'source.vtu').read_bytes()
    assert sha(raw) == record['source_mesh_sha256']
    points, cells = source_mesh(raw)
    gradients, volumes = geometry(points, cells)
    keys = exterior(points, cells)
    fixed, loads = boundaries(points, cells, case, keys)
    results, values = [], []
    gates = protocol['gates']
    dm = np.transpose(points[cells[:, 1:]] - points[cells[:, :1]], (0, 2, 1))
    expected = cells.copy()
    positive = np.linalg.det(dm) > 0
    expected[positive] = expected[positive][:, [1, 0, 2, 3]]
    for step in (1, 2):
        path = f'native/1-procs/result_{step:03}.vtu'
        raw = (run / path).read_bytes()
        retained = next(item for item in record['results'] if item['file'] == path)
        assert retained['sha256'] == sha(raw) and retained['bytes'] == len(raw)
        reader = InlineVtk(raw)
        xyz = reader.array('Points')
        assert np.array_equal(xyz, points) or np.array_equal(xyz, points.astype(np.float32).astype(np.float64))
        assert np.array_equal(reader.array('Cells', 'connectivity').reshape(-1, 4), expected)
        assert np.array_equal(reader.array('Cells', 'offsets'), np.arange(1, len(cells) + 1) * 4)
        assert np.all(reader.array('Cells', 'types') == 10)
        time = [node for node in reader.root.findall('./UnstructuredGrid/FieldData/DataArray') if node.get('Name') == 'TimeValue']
        assert len(time) == 1 and np.array_equal(reader.array_node(time[0]), [float(step)])
        u = reader.array('PointData', 'Displacement')
        assert u.shape == points.shape and np.isfinite(u).all()
        values.append(u)
        result = evaluate(points, cells, u, gradients, volumes, fixed, loads, case['young_modulus_pa'], case['poisson_ratio'])
        checks = {
            'free_force_residual': result['free_residual_l2_n'] <= gates['free_residual_absolute_n'] + gates['free_residual_relative_l2'] * result['force_scale_n'],
            'reaction_force': result['reaction_force_error_n'] <= gates['reaction_force_absolute_n'] + gates['reaction_force_relative_error'] * result['force_scale_n'],
            'constraints': result['maximum_constraint_error_m'] <= gates['maximum_constraint_error_m'],
            'positive_deformed_elements': result['minimum_deformed_relative_jacobian'] > gates['minimum_deformed_relative_jacobian'],
        }
        results.append({'step': step, 'values': result, 'checks': checks, 'passed': all(checks.values())})
    report_raw = (run / 'displacement.json').read_bytes()
    assert sha(report_raw) == record['displacement_json_sha256']
    report = load(run / 'displacement.json', maximum_bytes=100_000_000)
    assert report['constitutive_model'] == 'neo_hookean_st91'
    assert np.array_equal(report['positions'], points) and np.array_equal(report['displacement'], values[1])
    assert sha((run / 'index.html').read_bytes()) == record['report_sha256']
    difference = float(np.linalg.norm(values[1] - values[0]))
    limit = gates['pseudo_step_absolute_m'] + gates['pseudo_step_relative_l2_difference'] * float(np.linalg.norm(values[1]))
    return {'schema': 'heart-native-passive-solid-audit-v1', 'scope': protocol['scope'],
            'passed': all(r['passed'] for r in results) and difference <= limit,
            'vertices': len(points), 'tetrahedra': len(cells), 'boundary_faces': len(keys),
            'execution_sha256': sha((run / 'execution.json').read_bytes()),
            'auditor_sha256': sha(Path(__file__).read_bytes()), 'results': results,
            'pseudo_step_difference_l2_m': difference, 'pseudo_step_limit_l2_m': limit,
            'energy_scope': protocol['energy_scope']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ['run', 'protocol', 'output']:
        parser.add_argument('--' + name, type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.run, load(args.protocol))
    result['protocol_file_sha256'] = sha(args.protocol.read_bytes())
    with args.output.open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps({'passed': result['passed'], 'vertices': result['vertices'], 'tetrahedra': result['tetrahedra']}))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
