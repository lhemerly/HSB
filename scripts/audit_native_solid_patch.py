#!/usr/bin/env python3
"""Independent SI affine-traction audit; development tool, not feature runtime.

Uses NumPy shape gradients and continuum stress/energy/force reconstruction.
It does not call Heart mechanics or svMultiPhysics assembly/recovery code.
"""
import argparse
import hashlib
import json
from pathlib import Path
import xml.etree.ElementTree as ET

import numpy as np

from verify_upstream_build_source import unique
from vtk_inline_reference import InlineVtk


def sha(data):
    return hashlib.sha256(data).hexdigest()


def load(path, maximum_bytes=16_000_000):
    raw = path.read_bytes()
    assert 0 < len(raw) <= maximum_bytes
    return json.loads(raw, object_pairs_hook=unique)


def source_mesh(raw):
    assert 0 < len(raw) <= 100_000_000
    assert b'<!DOCTYPE' not in raw.upper() and b'<!ENTITY' not in raw.upper()
    root = ET.fromstring(raw)
    assert root.tag == 'VTKFile' and root.get('type') == 'UnstructuredGrid'
    pieces = root.findall('./UnstructuredGrid/Piece')
    assert len(pieces) == 1
    piece = pieces[0]

    def array(section, name=None):
        nodes = piece.findall(section+'/DataArray')
        if name is not None:
            nodes = [x for x in nodes if x.get('Name') == name]
        assert len(nodes) == 1 and nodes[0].get('format') == 'ascii'
        words = (nodes[0].text or '').split()
        value = np.array([float(x) for x in words])
        assert np.isfinite(value).all()
        return value

    p = array('Points').reshape(-1, 3)
    c = array('Cells', 'connectivity')
    assert np.array_equal(c, np.trunc(c))
    c = c.astype(np.int64).reshape(-1, 4)
    assert p.shape == (int(piece.get('NumberOfPoints')), 3)
    assert len(c) == int(piece.get('NumberOfCells'))
    assert c.min() >= 0 and c.max() < len(p)
    assert np.array_equal(array('Cells', 'offsets'), np.arange(1, len(c)+1)*4)
    assert np.all(array('Cells', 'types') == 10)
    return p, c


def audit(run, analytical):
    record = load(run/'execution.json')
    case = load(run/'case.json')
    expected = load(analytical)
    assert record['schema'] == 'heart-native-solid-run-v1'
    assert record['status'] in ('completed_unvalidated', 'failed')
    assert case['schema'] == 'heart-native-solid-case-v1'
    assert expected['schema'] == 'heart-solid-traction-analytical-v1'
    assert case['coordinate_units'] == 'm'
    assert sha((run/'case.json').read_bytes()) == record['case_sha256']
    raw = (run/'source.vtu').read_bytes()
    assert sha(raw) == record['source_mesh_sha256']
    for item in record['inputs']:
        assert Path(item['file']).parts[0] == 'native'
        assert '..' not in Path(item['file']).parts
        assert sha((run/item['file']).read_bytes()) == item['sha256']
    assert sha((run/'solver.log').read_bytes()) == record['solver_log_sha256']
    points, cells = source_mesh(raw)
    e, nu, t = case['young_modulus_pa'], case['poisson_ratio'], expected['outward_traction_pa']
    length, n = expected['length_m'], expected['divisions']
    assert n in (2, 4, 8) and length == .01 and nu == .3
    assert expected['young_modulus_pa'] == e and expected['poisson_ratio'] == nu
    assert e > 0 and np.isfinite([e, nu, t]).all() and t != 0
    assert len(points) == (n+1)**3 and len(cells) == 6*n**3
    assert np.allclose(points.min(axis=0), 0, rtol=0, atol=1e-18)
    assert np.allclose(points.max(axis=0), length, rtol=0, atol=1e-18)
    target = points*np.array([t/e, -nu*t/e, -nu*t/e])
    stress_target = np.diag([t, 0., 0.])
    energy_target = t*t*length**3/(2*e)
    displacement_limit = float(1e-12+1e-6*np.max(np.abs(target)))
    stress_limit = 1e-5+1e-6*abs(t)
    energy_limit = 1e-16+1e-6*energy_target
    force_limit = 1e-10+1e-6*abs(t)*length**2

    # Independently form P1 gradients and positive volumes on input Float64 data.
    coords = points[cells]
    matrices = np.concatenate([np.ones((len(cells), 4, 1)), coords], axis=2)
    inverses = np.linalg.inv(matrices)
    gradients = np.transpose(inverses[:, 1:, :], (0, 2, 1))
    volumes = np.linalg.det(matrices)/6
    assert np.all(volumes > 0)
    assert abs(np.sum(volumes)-length**3) < 1e-18
    fixed = np.zeros_like(points, dtype=bool)
    external = np.zeros_like(points)
    assert len(case['boundaries']) == 4
    for axis, group in enumerate(case['boundaries'][:3]):
        assert group['type'] == 'zero_displacement'
        assert group['directions'] == [axis == k for k in range(3)]
        face = np.array(group['faces'], dtype=np.int64)
        assert face.shape == (2*n*n, 3)
        assert np.all(points[face][:, :, axis] == 0)
        fixed[np.unique(face), axis] = True
    group = case['boundaries'][3]
    assert group['type'] == 'normal_traction' and group['outward_pa'] == t
    faces = np.array(group['faces'], dtype=np.int64)
    assert faces.shape == (2*n*n, 3)
    assert np.all(points[faces][:, :, 0] == length)
    xyz = points[faces]
    area_vectors = np.cross(xyz[:, 1]-xyz[:, 0], xyz[:, 2]-xyz[:, 0])/2
    assert np.all(area_vectors[:, 0] > 0) and np.all(area_vectors[:, 1:] == 0)
    np.add.at(external, faces.reshape(-1), np.repeat(t*area_vectors/3, 3, axis=0))
    assert np.max(np.abs(external.sum(axis=0)-[t*length**2, 0, 0])) < 1e-14
    mu, lam = e/(2*(1+nu)), e*nu/((1+nu)*(1-2*nu))
    results, values = [], []
    for step in (1, 2):
        path = f'native/1-procs/result_{step:03}.vtu'
        raw = (run/path).read_bytes()
        if record['status'] == 'completed_unvalidated':
            retained = [x for x in record['results'] if x['file'] == path]
            assert len(retained) == 1 and retained[0]['sha256'] == sha(raw) and retained[0]['bytes'] == len(raw)
        reader = InlineVtk(raw)
        actual_points = reader.array('Points')
        native_cells = reader.array('Cells', 'connectivity').reshape(-1, 4)
        assert np.array_equal(reader.array('Cells', 'offsets'), np.arange(1, len(cells)+1)*4)
        assert np.all(reader.array('Cells', 'types') == 10)
        original_exact = np.array_equal(actual_points, points)
        quantized_exact = np.array_equal(actual_points, points.astype(np.float32).astype(np.float64))
        # The pinned read_msh.cpp check_tet_conn flips slots 0/1 on positive
        # determinants. Cell order and all vertex identities remain exact.
        assert (original_exact or quantized_exact) and np.array_equal(native_cells, cells[:, [1, 0, 2, 3]])
        time_nodes = reader.root.findall('./UnstructuredGrid/FieldData/DataArray')
        time_nodes = [x for x in time_nodes if x.get('Name') == 'TimeValue']
        assert len(time_nodes) == 1
        assert np.array_equal(reader.array_node(time_nodes[0]), [float(step)])
        displacement = reader.array('PointData', 'Displacement')
        assert displacement.shape == points.shape
        values.append(displacement)
        gradient_u = np.einsum('eai,eaj->eij', displacement[cells], gradients)
        strain = (gradient_u+np.transpose(gradient_u, (0, 2, 1)))/2
        stress = 2*mu*strain+lam*np.trace(strain, axis1=1, axis2=2)[:, None, None]*np.eye(3)
        energy = .5*np.sum(volumes*np.einsum('eij,eij->e', strain, stress))
        internal = np.zeros_like(points)
        element_force = volumes[:, None, None]*np.einsum('eij,eaj->eai', stress, gradients)
        np.add.at(internal, cells.reshape(-1), element_force.reshape(-1, 3))
        residual = internal-external
        reactions = np.where(fixed, residual, 0)
        force_balance = reactions.sum(axis=0)+external.sum(axis=0)
        errors = {
            'displacement_max_m': float(np.max(np.abs(displacement-target))),
            'reconstructed_stress_max_pa': float(np.max(np.abs(stress-stress_target))),
            'energy_abs_j': float(abs(energy-energy_target)),
            'free_force_residual_max_n': float(np.max(np.abs(residual[~fixed]))),
            'resultant_max_n': float(np.max(np.abs(force_balance))),
            'support_reaction_error_n': float(abs(reactions[:, 0].sum()+t*length**2)),
            'energy_work_error_j': float(abs(energy-.5*np.sum(external*displacement))),
        }
        bounds = dict(zip(errors, [displacement_limit, stress_limit, energy_limit, force_limit, force_limit, force_limit, energy_limit]))
        checks = {k: bool(v <= bounds[k]) for k, v in errors.items()}
        results.append({'file': path, 'sha256': sha(raw), 'original_float64_coordinate_gate': original_exact,
                        'exact_float32_coordinate_conversion': quantized_exact,
                        'connectivity_exact_after_declared_local_permutation': True, 'pseudo_time_exact': True,
                        'errors': errors, 'bounds': bounds, 'checks': checks,
                        'strain_energy_j': float(energy), 'expected_energy_j': energy_target,
                        'passed': all(checks.values())})
    change = float(np.max(np.abs(values[1]-values[0])))
    if record['status'] == 'completed_unvalidated':
        assert sha((run/'index.html').read_bytes()) == record['report_sha256']
        assert sha((run/'displacement.json').read_bytes()) == record['displacement_json_sha256']
    return {'schema': 'heart-native-solid-patch-audit-v1', 'passed': all(x['passed'] for x in results) and change <= displacement_limit,
            'execution_sha256': sha((run/'execution.json').read_bytes()), 'source_mesh_sha256': sha((run/'source.vtu').read_bytes()),
            'case_sha256': record['case_sha256'], 'solver_sha256': record['solver_sha256'],
            'auditor_sha256': sha(Path(__file__).read_bytes()), 'divisions': n,
            'young_modulus_pa': e, 'traction_pa': t, 'vertices': len(points), 'tetrahedra': len(cells),
            'pseudo_step_change_m': change, 'pseudo_step_change_limit_m': displacement_limit,
            'results': results,
            'scope': 'affine static analytical traction control only; independent displacement-derived stress, energy and nodal force checks; no stress recovery, spatial convergence order, dynamic, anatomical or medical validation',
            'original_exact_coordinate_gate': 'failed when native vtkPoints quantizes to Float32; revised exact conversion contract recorded separately'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--run', type=Path, required=True)
    parser.add_argument('--analytical', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    result = audit(args.run, args.analytical)
    encoded = json.dumps(result, indent=2, allow_nan=False)+'\n'
    with args.output.open('x') as stream:
        stream.write(encoded)
    print(json.dumps({'passed': result['passed'], 'output': str(args.output)}))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
