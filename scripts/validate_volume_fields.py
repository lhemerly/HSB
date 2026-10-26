#!/usr/bin/env python3
"""Independent NumPy P1, traction, flux and analytic convergence checks."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import numpy as np


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--input', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    source = json.loads(args.input.read_text())
    assert source['schema'] == 'hemo-si-volume-fields-validation-v1'
    assert source['kind'] == 'manufactured_planar_poiseuille_channel'
    assert source['wall_shear_convention'] == 'fluid_on_wall_with_outward_fluid_normal'
    points = np.asarray(source['positions_m'], dtype=np.float64)
    cells = np.asarray(source['cells'], dtype=np.int64)
    faces = np.asarray([f['vertices'] for f in source['boundary']], dtype=np.int64)
    owners = np.asarray([f['cell'] for f in source['boundary']], dtype=np.int64)
    errors = {}

    def compare(name, actual, expected, atol=1e-12, rtol=1e-12):
        actual, expected = np.asarray(actual), np.asarray(expected)
        assert actual.shape == expected.shape, name
        assert np.isfinite(actual).all() and np.isfinite(expected).all(), name
        np.testing.assert_allclose(actual, expected, atol=atol, rtol=rtol, err_msg=name)
        errors[name] = float(np.max(np.abs(actual-expected)))

    # Direct dense linear solves provide an independent implementation of the
    # barycentric-gradient algebra used by the native geometric constructor.
    edge_matrices = points[cells[:, 1:]] - points[cells[:, :1]]
    volume = np.abs(np.linalg.det(edge_matrices)) / 6
    compare('cell_volumes_m3', source['cell_volumes_m3'], volume, atol=1e-22)
    compare('total_volume_m3', volume.sum(), 0.02*0.004*0.004, atol=1e-20)
    incidence = {}
    for i, cell in enumerate(cells):
        for omitted in range(4):
            face = tuple(sorted(np.delete(cell, omitted).tolist()))
            incidence.setdefault(face, []).append(i)
    boundary = {f: o[0] for f, o in incidence.items() if len(o) == 1}
    assert all(len(o) in (1, 2) for o in incidence.values())
    assert list(boundary.keys()) != []
    assert [tuple(sorted(f)) for f in faces.tolist()] == sorted(boundary)
    assert owners.tolist() == [boundary[f] for f in sorted(boundary)]
    cross = np.cross(points[faces[:, 1]]-points[faces[:, 0]], points[faces[:, 2]]-points[faces[:, 0]])
    area = np.linalg.norm(cross, axis=1)/2
    normal = cross/(2*area[:, None])
    centers = points[faces].mean(axis=1)
    assert (np.einsum('ij,ij->i', normal, points[cells[owners]].mean(axis=1)-centers) < 0).all()
    compare('boundary_area_m2', [f['area_m2'] for f in source['boundary']], area, atol=1e-20)
    compare('boundary_normals', [f['outward_normal'] for f in source['boundary']], normal)
    all_shear = []
    for i, frame in enumerate(source['frames']):
        u = np.asarray(frame['velocity_m_s'])
        expected_u = np.zeros_like(u)
        expected_u[:, 0] = source['amplitudes'][i]*0.25*(1-(points[:, 1]/0.002)**2)
        compare(f'{i}.input_velocity_m_s', u, expected_u)
        du = u[cells[:, 1:]]-u[cells[:, :1]]
        gradient = np.linalg.solve(edge_matrices, du).transpose(0, 2, 1)
        compare(f'{i}.gradient_per_second', frame['gradients_per_second'], gradient)
        strain = (gradient+gradient.transpose(0, 2, 1))/2
        rate = np.sqrt(2*np.sum(strain**2, axis=(1, 2)))
        compare(f'{i}.shear_rate_per_second', frame['shear_rates_per_second'], rate)
        velocity = u[faces].mean(axis=1)
        flux = area*np.einsum('ij,ij->i', velocity, normal)
        stress = 2*source['viscosity_pa_s']*strain[owners]
        traction = -np.einsum('ijk,ik->ij', stress, normal)
        shear = traction-np.einsum('ij,ij->i', traction, normal)[:, None]*normal
        all_shear.append(shear)
        fields = frame['boundary_fields']
        compare(f'{i}.boundary_velocity_m_s', [f['centroid_velocity_m_s'] for f in fields], velocity)
        compare(f'{i}.outward_flux_m3_s', [f['outward_flow_m3_s'] for f in fields], flux, atol=1e-20)
        compare(f'{i}.tangential_traction_pa', [f['fluid_on_exterior_tangential_traction_pa'] for f in fields], shear)
        compare(f'{i}.boundary_pressure_pa', [f['centroid_pressure_pa'] for f in fields], np.asarray(frame['pressure_pa'])[faces].mean(axis=1))
        div = np.trace(gradient, axis1=1, axis2=2)
        compare(f'{i}.integrated_divergence_m3_s', frame['integrated_divergence_m3_s'], volume@div, atol=1e-20)
        compare(f'{i}.net_flux_m3_s', frame['net_outward_flow_m3_s'], flux.sum(), atol=1e-20)
        compare(f'{i}.divergence_theorem_m3_s', flux.sum(), volume@div, atol=1e-20)
    wall = np.asarray(source['wall_faces'])
    samples = np.asarray(all_shear)[:, wall, :]
    time = np.asarray(source['times_seconds'])
    magnitude = np.linalg.norm(samples, axis=2)
    magnitude_integral = np.trapz(magnitude, time, axis=0)
    vector_integral = np.trapz(samples, time, axis=0)
    tawss = magnitude_integral/(time[-1]-time[0])
    osi = 0.5*(1-np.linalg.norm(vector_integral, axis=1)/magnitude_integral)
    assert [m['boundary_face'] for m in source['wall_metrics']] == wall.tolist()
    for name, expected in [('tawss_pa', tawss), ('osi', osi), ('peak_wss_pa', magnitude.max(axis=0))]:
        compare(name, [m[name] for m in source['wall_metrics']], expected)
    for record in source['refinements']:
        n = record['ny']
        compare(f'refinement{n}.shear_error_pa', record['maximum_wall_shear_error_pa'], 1/n)
        compare(f'refinement{n}.outlet_flux_m3_s', record['outlet_flow_m3_s'], (4/3*0.25*0.002*0.004)*(1-1/n**2), atol=1e-20)
    if source.get('bulk'):
        bulk = source['bulk']
        n = bulk['n']
        assert bulk['vertices'] == (n+1)**3 and bulk['cells'] == 6*n**3 and bulk['boundary_faces'] == 12*n**2
        compare('bulk.shear_error_pa', bulk['maximum_wall_shear_error_pa'], 1/n)
        compare('bulk.outlet_flow_m3_s', bulk['outlet_flow_m3_s'], (4/3*0.25*0.002*0.004)*(1-1/n**2), atol=1e-20)
        compare('bulk.divergence_theorem_residual_m3_s', bulk['divergence_theorem_residual_m3_s'], 0, atol=1e-20)
    report = {'schema': 'hemo-volume-fields-independent-check-v1', 'passed': True,
              'kind': source['kind'], 'input_sha256': sha(args.input),
              'validator_sha256': sha(Path(__file__)), 'python': platform.python_version(), 'numpy': np.__version__,
              'checks': len(errors), 'maximum_absolute_errors': errors,
              'verified_refinement_orders': {'wall_shear': 1, 'volume_flow': 2},
              'scientific_acceptance': False, 'surrogate_units_resolved': False,
              'scope': 'Authored SI analytic flow and independent dense P1 reconstruction; no model, patient data or clinical validation.'}
    with args.output.open('x') as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps({'passed': True, 'checks': len(errors), 'largest_absolute_error': max(errors.values())}))


if __name__ == '__main__':
    main()
