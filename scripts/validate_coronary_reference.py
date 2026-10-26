#!/usr/bin/env python3
"""Independent full-volume import and physical-observation checks on pinned data."""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def reference(path):
    report = json.loads((path / 'reference.json').read_text())
    for name, expected in report['output_sha256'].items():
        assert sha(path / name) == expected, name
    return report, np.load(path / 'mesh.npz'), np.load(path / 'fields.npz')


def write(path, report):
    with path.open('x') as stream:
        json.dump(report, stream, indent=2)
        stream.write('\n')
    print(json.dumps(report, indent=2))


def compare_import(ref, native, output):
    source, mesh, fields = reference(ref)
    report = json.loads((native / 'result.json').read_text())
    assert report['schema'] == 'hemo-vtu-import-result-v1'
    assert report['points'] == source['points'] and report['cells'] == source['tetrahedra']
    assert report['boundary_faces'] == source['boundary_faces']
    assert report['metres_per_source_unit'] == 0.01
    assert report['physical_units_verified'] is False and report['timestamps_verified'] is False
    p = np.fromfile(native / report['positions_file'], dtype='<f8').reshape(-1, 3)
    c = np.fromfile(native / report['cells_file'], dtype='<u4').reshape(-1, 4)
    assert np.array_equal(p, mesh['positions']) and np.array_equal(c, mesh['cells'])
    assert {x['name'] for x in report['point_arrays']} == set(fields.files)
    for record in report['point_arrays']:
        a = fields[record['name']]
        actual = np.fromfile(native / record['file'], dtype='<f8')
        assert record['components'] == (1 if a.ndim == 1 else a.shape[1])
        assert actual.size == record['scalars'] == a.size
        assert np.array_equal(actual, a.reshape(-1)), record['name']
    vertices = mesh['positions'][mesh['cells']] * 0.01
    edges = (vertices[:, 1:] - vertices[:, :1]).transpose(0, 2, 1)
    volume = float(np.abs(np.linalg.det(edges)).sum() / 6)
    assert np.isclose(volume, report['volume_m3_under_declared_scale'], rtol=1e-11, atol=1e-18)
    write(output, {'schema': 'hemo-coronary-import-comparison-v1', 'passed': True,
                   'positions_exact': len(p), 'tetrahedra_exact': len(c),
                   'selected_arrays_exact': len(fields.files), 'boundary_faces': source['boundary_faces'],
                   'volume_m3_under_declared_scale': volume,
                   'scientific_units_acceptance': False, 'full_system_complete': False})


def prepare_fields(ref, output):
    _, mesh, _ = reference(ref)
    request = {'schema': 'hemo-volume-reference-observations-v1',
               'metres_per_source_unit': 0.01, 'velocity_to_m_s': 0.01,
               'pressure_to_pa': 0.1, 'viscosity_pa_s': 0.004,
               'source_units_status': 'declared_unverified', 'wall_label': 1,
               'boundary_faces': np.column_stack([mesh['boundary_faces'], mesh['boundary_labels']]).tolist(),
               'snapshots': [{'id': str(i), 'velocity_array': f'velocity_{i:05}', 'pressure_array': f'pressure_{i:05}'}
                             for i in range(4000, 5000, 50)]}
    with output.open('x') as stream:
        json.dump(request, stream)
    print(json.dumps({'boundary_faces': len(request['boundary_faces']), 'snapshots': len(request['snapshots']),
                      'config_sha256': sha(output)}))


def compare_fields(ref, native, output):
    source, mesh, fields = reference(ref)
    report = json.loads((native / 'observations.json').read_text())
    assert report['schema'] == 'hemo-volume-reference-observations-v1'
    assert report['source_units_status'] == 'declared_unverified'
    assert report['physical_units_verified'] is False and report['timestamps_verified'] is False
    assert len(report['snapshots']) == 20
    p, c, faces = mesh['positions'] * 0.01, mesh['cells'], mesh['boundary_faces']
    area_vectors = mesh['boundary_outward_area_vectors'] * 0.01 ** 2
    area = np.linalg.norm(area_vectors, axis=1)
    normal = area_vectors / area[:, None]
    edges = (p[c[:, 1:]] - p[c[:, :1]]).transpose(0, 2, 1)
    inverse = np.linalg.inv(edges)
    volume = np.abs(np.linalg.det(edges)) / 6
    checks = []
    def close(name, actual, expected, rtol=2e-9, atol=1e-14):
        assert np.allclose(actual, expected, rtol=rtol, atol=atol), (name, np.max(np.abs(np.asarray(actual)-expected)))
        checks.append(name)
    for row, step in zip(report['snapshots'], range(4000, 5000, 50)):
        assert row['id'] == str(step)
        velocity = fields[f'velocity_{step:05}'] * 0.01
        pressure = fields[f'pressure_{step:05}'] * 0.1
        gradient = (velocity[c[:, 1:]] - velocity[c[:, :1]]).transpose(0, 2, 1) @ inverse
        divergence = np.trace(gradient, axis1=1, axis2=2)
        face_u, face_p = velocity[faces], pressure[faces]
        flux = np.einsum('ij,ij->i', face_u.mean(axis=1), area_vectors)
        pu = (face_p.sum(axis=1)[:, None] * face_u.sum(axis=1) + (face_p[:, :, None] * face_u).sum(axis=1)) / 12
        power = np.einsum('ij,ij->i', pu, area_vectors)
        close(f'{step}/net_flow', row['net_outward_flow_m3_s'], flux.sum())
        close(f'{step}/pressure_power', row['net_outward_pressure_power_w'], power.sum())
        close(f'{step}/integrated_divergence', row['integrated_divergence_m3_s'], np.dot(divergence, volume))
        close(f'{step}/maximum_divergence', row['maximum_absolute_divergence_per_second'], np.abs(divergence).max(), atol=1e-10)
        close(f'{step}/volume', row['volume_m3'], volume.sum())
        assert len(row['ports']) == 8
        for port, label in zip(row['ports'], range(2, 10)):
            assert port['id'] == label
            mask = mesh['boundary_labels'] == label
            close(f'{step}/{label}/area', port['area_m2'], area[mask].sum())
            close(f'{step}/{label}/flow', port['outward_flow_m3_s'], flux[mask].sum())
            close(f'{step}/{label}/pressure', port['area_mean_pressure_pa'], np.dot(face_p.mean(axis=1)[mask], area[mask]) / area[mask].sum())
            close(f'{step}/{label}/power', port['outward_pressure_power_w'], power[mask].sum())
        wall = mesh['boundary_labels'] == 1
        close(f'{step}/wall_flow', row['wall_outward_flow_m3_s'], flux[wall].sum())
        if step == 4000:
            actual = np.fromfile(native / 'first-gradient.f64', dtype='<f8').reshape(-1, 3, 3)
            close('all first-frame velocity gradients', actual, gradient, rtol=2e-8, atol=1e-9)
            g = gradient[mesh['boundary_owner_cells']]
            stress_n = np.einsum('ijk,ik->ij', 0.004 * (g + g.transpose(0, 2, 1)), normal)
            traction = -stress_n + normal * np.einsum('ij,ij->i', stress_n, normal)[:, None]
            actual = np.fromfile(native / 'first-boundary-traction.f64', dtype='<f8').reshape(-1, 3)
            close('all first-frame boundary tractions', actual, traction, rtol=2e-8, atol=1e-10)
    write(output, {'schema': 'hemo-coronary-physical-comparison-v1', 'passed': True,
                   'snapshots': 20, 'ports_per_snapshot': 8, 'numerical_comparisons': len(checks),
                   'first_frame_cells': len(c), 'first_frame_boundary_faces': len(faces),
                   'checks': checks, 'units': 'SI under declared CGS hypothesis only',
                   'scientific_units_acceptance': False, 'full_system_complete': False})


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest='command', required=True)
    for name in ['import', 'fields']:
        p = sub.add_parser(name)
        p.add_argument('reference', type=Path); p.add_argument('native', type=Path); p.add_argument('output', type=Path)
    p = sub.add_parser('prepare-fields'); p.add_argument('reference', type=Path); p.add_argument('output', type=Path)
    args = parser.parse_args()
    if args.command == 'prepare-fields':
        prepare_fields(args.reference, args.output)
    else:
        (compare_import if args.command == 'import' else compare_fields)(args.reference, args.native, args.output)
