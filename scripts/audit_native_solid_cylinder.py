#!/usr/bin/env python3
"""Independent displacement/stress/energy/force checks for a plane-strain cylinder.

Four-point quadrature estimates errors on the faceted discrete volume. The exact
energy uses the curved reference domain. No native or Heart assembly is called.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np

from audit_native_solid_patch import load, sha, source_mesh
from vtk_inline_reference import InlineVtk

REFERENCE = 'https://solidmechanics.org/Text/Chapter4_1/Chapter4_1.php'


def exact(points, modulus, nu, pressure, inner, outer):
    r2 = np.sum(points[..., :2]**2, axis=-1)
    assert np.all(r2 > 0)
    a = pressure*inner**2/(outer**2-inner**2)
    b = pressure*inner**2*outer**2/(outer**2-inner**2)
    displacement = np.zeros_like(points)
    displacement[..., :2] = ((1+nu)/modulus*((1-2*nu)*a+b/r2))[..., None]*points[..., :2]
    stress = np.zeros((*points.shape[:-1], 3, 3))
    stress[..., 0, 0] = a+b/r2-2*b*points[..., 0]**2/r2**2
    stress[..., 1, 1] = a+b/r2-2*b*points[..., 1]**2/r2**2
    stress[..., 0, 1] = stress[..., 1, 0] = -2*b*points[..., 0]*points[..., 1]/r2**2
    stress[..., 2, 2] = 2*nu*a
    return displacement, stress


def audit(run, analytical):
    record = load(run/'execution.json')
    case = load(run/'case.json')
    expected = load(analytical)
    assert record['schema'] == 'heart-native-solid-run-v1' and record['status'] == 'completed_unvalidated'
    assert expected['schema'] == 'heart-solid-cylinder-analytical-v1'
    assert case['schema'] == 'heart-native-solid-case-v1' and case['coordinate_units'] == 'm'
    assert sha((run/'case.json').read_bytes()) == record['case_sha256']
    assert sha((run/'source.vtu').read_bytes()) == record['source_mesh_sha256']
    assert sha((run/'solver.log').read_bytes()) == record['solver_log_sha256']
    assert sha((run/'index.html').read_bytes()) == record['report_sha256']
    assert sha((run/'displacement.json').read_bytes()) == record['displacement_json_sha256']
    for item in record['inputs']:
        assert Path(item['file']).parts[0] == 'native' and '..' not in Path(item['file']).parts
        assert sha((run/item['file']).read_bytes()) == item['sha256']
    points, cells = source_mesh((run/'source.vtu').read_bytes())
    inner, outer, length = [expected[k] for k in ('inner_radius_m', 'outer_radius_m', 'length_m')]
    modulus, nu = case['young_modulus_pa'], case['poisson_ratio']
    pressure, n = expected['internal_pressure_pa'], expected['radial_divisions']
    assert (inner, outer, length, nu) == (.005, .01, .005, .3)
    assert expected['young_modulus_pa'] == modulus and expected['poisson_ratio'] == nu
    assert pressure > 0 and np.isfinite([modulus, nu, pressure]).all() and modulus > 0
    assert n in (2, 4, 8, 16) and expected['angular_divisions'] == 4*n and expected['axial_divisions'] == n
    assert len(points) == (n+1)**2*(4*n+1) and len(cells) == 24*n**3
    coords = points[cells]
    matrices = np.concatenate([np.ones((len(cells), 4, 1)), coords], axis=2)
    determinants = np.linalg.det(matrices)
    assert np.all(determinants > 0)
    volumes = determinants/6
    polygon_volume = (4*n)*math.sin(math.pi/(8*n))/2*(outer**2-inner**2)*length
    assert abs(float(volumes.sum())-polygon_volume) <= 1e-18
    gradients = np.transpose(np.linalg.inv(matrices)[:, 1:, :], (0, 2, 1))
    high, low = (5+3*math.sqrt(5))/20, (5-math.sqrt(5))/20
    bary = np.full((4, 4), low)
    np.fill_diagonal(bary, high)
    quadrature = np.einsum('qa,eai->eqi', bary, coords)
    target, target_stress = exact(quadrature, modulus, nu, pressure, inner, outer)
    target_nodes, _ = exact(points, modulus, nu, pressure, inner, outer)
    ua, _ = exact(np.array([[inner, 0., 0.]]), modulus, nu, pressure, inner, outer)
    target_energy = .5*pressure*(math.pi/2)*inner*length*ua[0, 0]
    displacement_limit = float(1e-12+1e-6*np.max(np.abs(target_nodes)))
    force_limit = 1e-10+1e-6*pressure*inner*length
    work_limit = float(1e-16+1e-6*target_energy)
    fixed = np.zeros_like(points, dtype=bool)
    external = np.zeros_like(points)
    assert len(case['boundaries']) == 5
    conditions = [(0, 0., 2*n*n), (1, 0., 2*n*n), (2, 0., 8*n*n), (2, length, 8*n*n)]
    for group, (axis, value, count) in zip(case['boundaries'][:4], conditions):
        assert group['type'] == 'zero_displacement' and group['directions'] == [axis == k for k in range(3)]
        faces = np.array(group['faces'], dtype=np.int64)
        assert faces.shape == (count, 3) and np.all(points[faces][:, :, axis] == value)
        fixed[np.unique(faces), axis] = True
    group = case['boundaries'][4]
    assert group['type'] == 'normal_traction' and group['outward_pa'] == -pressure
    faces = np.array(group['faces'], dtype=np.int64)
    assert faces.shape == (8*n*n, 3)
    xyz = points[faces]
    assert np.allclose(np.linalg.norm(xyz[..., :2], axis=2), inner, rtol=0, atol=1e-17)
    area_vectors = np.cross(xyz[:, 1]-xyz[:, 0], xyz[:, 2]-xyz[:, 0])/2
    assert np.all(np.einsum('fi,fi->f', area_vectors, xyz.mean(axis=1)) < 0)
    np.add.at(external, faces.reshape(-1), np.repeat(-pressure*area_vectors/3, 3, axis=0))
    target_force = np.array([pressure*inner*length, pressure*inner*length, 0.])
    assert np.max(np.abs(external.sum(axis=0)-target_force)) <= 1e-14
    mu, lam = modulus/(2*(1+nu)), modulus*nu/((1+nu)*(1-2*nu))
    results, states = [], []
    for step in (1, 2):
        relative = f'native/1-procs/result_{step:03}.vtu'
        raw = (run/relative).read_bytes()
        descriptor = [x for x in record['results'] if x['file'] == relative]
        assert len(descriptor) == 1 and descriptor[0]['sha256'] == sha(raw) and descriptor[0]['bytes'] == len(raw)
        reader = InlineVtk(raw)
        output_points = reader.array('Points')
        assert np.array_equal(output_points, points) or np.array_equal(output_points, points.astype(np.float32).astype(np.float64))
        assert np.array_equal(reader.array('Cells', 'connectivity').reshape(-1, 4), cells[:, [1, 0, 2, 3]])
        assert np.array_equal(reader.array('Cells', 'offsets'), np.arange(1, len(cells)+1)*4)
        assert np.all(reader.array('Cells', 'types') == 10)
        nodes = [x for x in reader.root.findall('./UnstructuredGrid/FieldData/DataArray') if x.get('Name') == 'TimeValue']
        assert len(nodes) == 1 and np.array_equal(reader.array_node(nodes[0]), [float(step)])
        displacement = reader.array('PointData', 'Displacement')
        assert displacement.shape == points.shape
        states.append(displacement)
        gradient_u = np.einsum('eai,eaj->eij', displacement[cells], gradients)
        strain = (gradient_u+np.transpose(gradient_u, (0, 2, 1)))/2
        stress = 2*mu*strain+lam*np.trace(strain, axis1=1, axis2=2)[:, None, None]*np.eye(3)
        approximate = np.einsum('qa,eai->eqi', bary, displacement[cells])
        weighted = volumes[:, None]/4
        u_error = math.sqrt(float(np.sum(weighted*np.sum((approximate-target)**2, axis=2))/np.sum(weighted*np.sum(target**2, axis=2))))
        s_error = math.sqrt(float(np.sum(weighted*np.sum((stress[:, None]-target_stress)**2, axis=(2, 3)))/np.sum(weighted*np.sum(target_stress**2, axis=(2, 3)))))
        energy = float(.5*np.sum(volumes*np.einsum('eij,eij->e', strain, stress)))
        internal = np.zeros_like(points)
        element_force = volumes[:, None, None]*np.einsum('eij,eaj->eai', stress, gradients)
        np.add.at(internal, cells.reshape(-1), element_force.reshape(-1, 3))
        residual = internal-external
        reactions = np.where(fixed, residual, 0)
        errors = {'free_force_residual_max_n': float(np.max(np.abs(residual[~fixed]))),
                  'resultant_max_n': float(np.max(np.abs(reactions.sum(axis=0)+external.sum(axis=0)))),
                  'x_support_error_n': float(abs(reactions[:, 0].sum()+target_force[0])),
                  'y_support_error_n': float(abs(reactions[:, 1].sum()+target_force[1])),
                  'energy_work_error_j': float(abs(energy-.5*np.sum(external*displacement)))}
        bounds = {k: work_limit if k == 'energy_work_error_j' else force_limit for k in errors}
        checks = {k: bool(v <= bounds[k]) for k, v in errors.items()}
        results.append({'file': relative, 'sha256': sha(raw), 'relative_displacement_l2': u_error,
                        'relative_stress_l2': s_error, 'relative_energy_error': float(abs(energy-target_energy)/target_energy),
                        'strain_energy_j': energy, 'reference_energy_j': float(target_energy), 'errors': errors,
                        'bounds': bounds, 'checks': checks, 'balance_passed': all(checks.values())})
    change = float(np.max(np.abs(states[1]-states[0])))
    return {'schema': 'heart-native-solid-cylinder-audit-v1', 'radial_divisions': n,
            'vertices': len(points), 'tetrahedra': len(cells), 'solver_sha256': record['solver_sha256'],
            'runner_sha256': record['runner_sha256'],
            'execution_sha256': sha((run/'execution.json').read_bytes()), 'case_sha256': record['case_sha256'],
            'source_mesh_sha256': record['source_mesh_sha256'], 'auditor_sha256': sha(Path(__file__).read_bytes()),
            'reference': REFERENCE+' section 4.1.9, plane strain, zero outer pressure',
            'results': results, 'pseudo_step_change_m': change, 'pseudo_step_change_limit_m': displacement_limit,
            'balance_and_repeat_passed': all(x['balance_passed'] for x in results) and change <= displacement_limit,
            'quadrature': 'four equal-weight symmetric tetrahedron points; error estimated over faceted volume',
            'scope': 'idealized static linear-elastic pressure cylinder; spatial acceptance evaluated by a separate three-mesh study; no nonlinear tissue, anatomical, dynamic or medical validation'}


def study(audits):
    levels = [a['radial_divisions'] for a in audits]
    assert levels in ([2, 4, 8], [4, 8, 16])
    assert len({a['solver_sha256'] for a in audits}) == 1
    metrics = ['relative_displacement_l2', 'relative_stress_l2', 'relative_energy_error']
    checks, ratios, rates = {}, {}, {}
    for metric in metrics:
        values = [max(r[metric] for r in a['results']) for a in audits]
        assert all(math.isfinite(v) and v > 0 for v in values)
        ratios[metric] = [values[i+1]/values[i] for i in (0, 1)]
        rates[metric] = [-math.log2(r) for r in ratios[metric]]
        checks[metric+'_refines'] = all(r <= .65 for r in ratios[metric])
        checks[metric+'_fine'] = values[2] <= (.1 if metric == 'relative_stress_l2' else .02)
    checks['all_balance_and_repeat'] = all(a['balance_and_repeat_passed'] for a in audits)
    return {'schema': 'heart-native-solid-cylinder-refinement-v1', 'passed': all(checks.values()),
            'mesh_levels': levels, 'checks': checks, 'ratios': ratios, 'observed_rates': rates, 'cases': audits,
            'scope': 'three-mesh combined geometry/linear-tetrahedron refinement on one plane-strain cylinder; four-point error estimates; no proof of asymptotic or general convergence, dynamics, nonlinear tissue, anatomical or medical validation'}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--suite', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--first-divisions', type=int, choices=(2, 4), default=2)
    args = parser.parse_args()
    audits = [audit(args.suite/f'n{n}-run', args.suite/f'n{n}-case'/'analytical.json') for n in (args.first_divisions, 2*args.first_divisions, 4*args.first_divisions)]
    result = study(audits)
    encoded = json.dumps(result, indent=2, allow_nan=False)+'\n'
    with args.output.open('x') as stream:
        stream.write(encoded)
    print(json.dumps({'passed': result['passed'], 'checks': result['checks'], 'output': str(args.output)}))
    raise SystemExit(0 if result['passed'] else 1)


if __name__ == '__main__':
    main()
