#!/usr/bin/env python3
"""Independent P1 linear-elastic balance audit; no Heart/native assembly code.

Uses the independent VTK readers and NumPy. Research verification only; an
algebraic force/energy check is not anatomical or medical validation.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from audit_native_solid_patch import source_mesh, sha, load
from vtk_inline_reference import InlineVtk


def evaluate(points, cells, displacement, external, fixed, modulus, poisson):
    xyz = points[cells]
    dm = np.transpose(xyz[:, 1:] - xyz[:, :1], (0, 2, 1))
    inverse = np.linalg.inv(dm)
    gradients = np.concatenate([-inverse.sum(axis=1)[:, None, :], inverse], axis=1)
    volumes = np.abs(np.linalg.det(dm)) / 6
    assert np.isfinite(volumes).all() and np.all(volumes > 0)
    du = np.einsum('eai,eaj->eij', displacement[cells], gradients)
    strain = (du + du.transpose(0, 2, 1)) / 2
    mu = modulus / (2 * (1 + poisson))
    lam = modulus * poisson / ((1 + poisson) * (1 - 2 * poisson))
    stress = 2 * mu * strain + lam * np.trace(strain, axis1=1, axis2=2)[:, None, None] * np.eye(3)
    energy = .5 * np.sum(volumes * np.einsum('eij,eij->e', strain, stress))
    forces = volumes[:, None, None] * np.einsum('eij,eaj->eai', stress, gradients)
    internal = np.zeros_like(points)
    np.add.at(internal, cells.reshape(-1), forces.reshape(-1, 3))
    residual = internal - external
    reactions = np.where(fixed, residual, 0)
    work = np.sum(external * displacement)
    force_scale = float(np.linalg.norm(external))
    free = float(np.linalg.norm(residual[~fixed]))
    balance = float(np.linalg.norm(reactions.sum(0) + external.sum(0)))
    result = {
        'strain_energy_j': float(energy), 'external_work_j': float(work),
        'force_scale_n': force_scale, 'free_residual_l2_n': free,
        'reaction_force_error_n': balance,
        'energy_work_error_j': float(abs(2 * energy - work)),
        'energy_work_scale_j': float(max(abs(2 * energy), abs(work))),
        'maximum_constraint_error_m': float(np.max(np.abs(displacement[fixed]))),
        'maximum_strain_frobenius': float(np.max(np.linalg.norm(strain, axis=(1, 2)))),
        'minimum_deformed_relative_jacobian': float(np.linalg.det(np.eye(3) + du).min()),
        'maximum_displacement_m': float(np.linalg.norm(displacement, axis=1).max()),
    }
    assert np.isfinite(list(result.values())).all()
    return result


def audit(run, protocol):
    record = load(run / 'execution.json')
    case = load(run / 'case.json', maximum_bytes=100_000_000)
    assert record['status'] == 'completed_unvalidated'
    assert case['coordinate_units'] == 'm'
    assert sha((run / 'case.json').read_bytes()) == record['case_sha256']
    raw = (run / 'source.vtu').read_bytes()
    assert sha(raw) == record['source_mesh_sha256']
    points, cells = source_mesh(raw)
    # Find the unique tetrahedron adjacent to each exterior facet, independently
    # of Heart's boundary winding or boundary-list implementation.
    local = np.array([[1, 2, 3], [0, 3, 2], [0, 1, 3], [0, 2, 1]])
    all_faces = np.sort(cells[:, local].reshape(-1, 3), axis=1)
    faces, first, count = np.unique(all_faces, axis=0, return_index=True, return_counts=True)
    assert np.all((count == 1) | (count == 2))
    exterior, owner = faces[count == 1], first[count == 1] // 4
    keys = {tuple(face): int(cell) for face, cell in zip(exterior, owner)}
    assigned = set()
    fixed = np.zeros_like(points, dtype=bool)
    external = np.zeros_like(points)
    for group in case['boundaries']:
        face = np.array(group['faces'], dtype=np.int64)
        assert face.ndim == 2 and face.shape[1] == 3 and len(face)
        owning = []
        for f in face:
            key = tuple(sorted(f))
            assert key in keys and key not in assigned
            assigned.add(key)
            owning.append(keys[key])
        if group['type'] == 'zero_displacement':
            for axis, enabled in enumerate(group['directions']):
                if enabled:
                    fixed[np.unique(face), axis] = True
        else:
            assert group['type'] == 'normal_traction'
            xyz = points[face]
            area = np.cross(xyz[:, 1] - xyz[:, 0], xyz[:, 2] - xyz[:, 0]) / 2
            inward = np.einsum('fi,fi->f', area, points[cells[owning]].mean(1) - xyz.mean(1)) > 0
            area[inward] *= -1
            np.add.at(external, face.reshape(-1), np.repeat(group['outward_pa'] * area / 3, 3, axis=0))
    g = protocol['gates']
    results, values = [], []
    for step in (1, 2):
        path = f'native/1-procs/result_{step:03}.vtu'
        raw = (run / path).read_bytes()
        retained = next(item for item in record['results'] if item['file'] == path)
        assert retained['sha256'] == sha(raw) and retained['bytes'] == len(raw)
        reader = InlineVtk(raw)
        p = reader.array('Points')
        assert np.array_equal(p, points) or np.array_equal(p, points.astype(np.float32).astype(np.float64))
        # The pinned native convention is negative signed determinant. Preserve
        # already-negative source cells; swap 0/1 only for positive ones.
        dm = np.transpose(points[cells[:, 1:]] - points[cells[:, :1]], (0, 2, 1))
        expected = cells.copy()
        positive = np.linalg.det(dm) > 0
        expected[positive] = expected[positive][:, [1, 0, 2, 3]]
        assert np.array_equal(reader.array('Cells', 'connectivity').reshape(-1, 4), expected)
        assert np.array_equal(reader.array('Cells','offsets'),np.arange(1,len(cells)+1)*4)
        assert np.all(reader.array('Cells','types')==10)
        time=[node for node in reader.root.findall('./UnstructuredGrid/FieldData/DataArray')if node.get('Name')=='TimeValue']
        assert len(time)==1 and np.array_equal(reader.array_node(time[0]),[float(step)])
        u = reader.array('PointData', 'Displacement')
        assert u.shape == points.shape and np.isfinite(u).all()
        values.append(u)
        result = evaluate(points, cells, u, external, fixed, case['young_modulus_pa'], case['poisson_ratio'])
        checks = {
            'free_force_residual': result['free_residual_l2_n'] <= g['free_residual_absolute_n'] + g['free_residual_relative_l2'] * result['force_scale_n'],
            'reaction_force': result['reaction_force_error_n'] <= g['reaction_force_absolute_n'] + g['reaction_force_relative_error'] * result['force_scale_n'],
            'energy_work': result['energy_work_error_j'] <= g['energy_work_absolute_j'] + g['energy_work_relative_error'] * result['energy_work_scale_j'],
            'constraints': result['maximum_constraint_error_m'] <= g['maximum_constraint_error_m'],
            'small_strain': result['maximum_strain_frobenius'] <= g['maximum_strain_frobenius'],
            'positive_deformed_elements': result['minimum_deformed_relative_jacobian'] > g['minimum_deformed_relative_jacobian'],
        }
        results.append({'step': step, 'values': result, 'checks': checks, 'passed': all(checks.values())})
    difference = float(np.linalg.norm(values[1] - values[0]))
    report=load(run/'displacement.json', maximum_bytes=100_000_000)
    assert sha((run/'displacement.json').read_bytes())==record['displacement_json_sha256']
    assert np.array_equal(report['positions'],points) and np.array_equal(report['displacement'],values[1])
    assert sha((run/'index.html').read_bytes())==record['report_sha256']
    limit = g['pseudo_step_absolute_m'] + g['pseudo_step_relative_l2_difference'] * float(np.linalg.norm(values[1]))
    return {'schema': 'heart-anatomy-linear-solid-audit-v1', 'scope': protocol['scope'],
            'passed': all(r['passed'] for r in results) and difference <= limit,
            'vertices': len(points), 'tetrahedra': len(cells), 'boundary_faces': len(exterior),
            'execution_sha256': sha((run / 'execution.json').read_bytes()),
            'protocol_canonical_json_sha256': sha(json.dumps(protocol, sort_keys=True).encode()),
            'auditor_sha256': sha(Path(__file__).read_bytes()), 'results': results,
            'pseudo_step_difference_l2_m': difference, 'pseudo_step_limit_l2_m': limit}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--run', type=Path, required=True)
    p.add_argument('--protocol', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    result = audit(args.run, load(args.protocol))
    result['protocol_file_sha256']=sha(args.protocol.read_bytes())
    with args.output.open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write('\n')
    print(json.dumps({'passed': result['passed'], 'vertices': result['vertices'], 'tetrahedra': result['tetrahedra']}))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
