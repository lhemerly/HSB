#!/usr/bin/env python3
"""Prepare a separate stratified healthy training case from frozen public assets.

The sampling/feature contract is written before CFD targets or boundary traces
are opened. Outlet-distance strata are geometric, not verified anatomical ROIs.
"""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import time
import zipfile

import numpy as np
from scipy.spatial import cKDTree

from coronary_case_data import Geometry, SCHEMA, sha, load_case
from coronary_stratified_sample import sample, nodal_volumes
from vtk_stream_reference import StreamVtk

ROOT = Path('data/coronary-healthy-validation/prepared-v5')
BASE = Path('data/native-geodesic-validation/healthy')
BINARY = Path('data/native-geodesic-validation/checks/volume_geodesic_reference-rust1.99.0')


def save(path, obj):
    with path.open('x') as stream:
        json.dump(obj, stream, indent=2, allow_nan=False); stream.write('\n')


def prepare(out):
    out.mkdir(parents=True, exist_ok=False); start = time.monotonic()
    source_paths = [Path(__file__), Path('scripts/coronary_case_data.py'),
                    Path('scripts/coronary_stratified_sample.py'), Path('scripts/vtk_stream_reference.py')]
    sources = {str(p): sha(p) for p in source_paths}
    (out/'sources').mkdir()
    for p in source_paths:
        shutil.copyfile(p, out/'sources'/p.name)
    inputs = {}

    def bind(path, expected=None):
        digest = sha(path)
        if expected is not None:
            assert digest == expected, str(path)
        inputs[str(path)] = digest
        return digest

    prep = json.loads((ROOT/'preparation.json').read_text()); bind(ROOT/'preparation.json')
    assert prep['case'] == '0066_H_CORO_H' and prep['exact_solver_boundary_witness']
    bind(BASE/'checks.json', sha('docs/evidence/native-geodesic-audit.json'))
    audit = json.loads((BASE/'checks.json').read_text()); assert audit['passed'] and audit['geometry_only']
    build = json.loads(Path('docs/evidence/native-geodesic-checks.json').read_text())
    bind(BINARY, build['binary_sha256'][str(BINARY)])
    for name in ['mesh.npz', 'result-geometry.vtu']:
        bind(ROOT/name, prep['output_sha256'][name])
    with np.load(ROOT/'mesh.npz', allow_pickle=False) as data:
        points, cells, faces, labels, old_sample = [data[k] for k in [
            'positions', 'cells', 'boundary_faces', 'boundary_labels', 'sampled_interior_nodes']]
    n = len(points); assert (n, len(cells)) == (701795, 3831813)
    interior = np.setdiff1d(np.arange(n, dtype=np.uint32), np.unique(faces))
    ports = prep['ports']; outlet_labels = np.array([p['label'] for p in ports if not p['is_inlet']])
    assert len(ports) == 26 and np.all(outlet_labels[1:] > outlet_labels[:-1])
    best = np.full(n, np.inf); owner = np.zeros(n, dtype=np.uint32)
    for label in outlet_labels:
        file = f'native-0/group-{label}-distances.f64'
        bind(BASE/file, audit['output_sha256'][file])
        distance = np.fromfile(BASE/file, dtype='<f8')
        assert distance.shape == (n,) and np.isfinite(distance).all()
        mask = distance < best; best[mask] = distance[mask]; owner[mask] = label
    selected, probability, counts, quotas = sample(interior, owner, outlet_labels)
    lumped = nodal_volumes(points, cells)
    native_admission = json.loads((ROOT/'project-admission.json').read_text())
    bind(ROOT/'project-admission.json', prep['output_sha256']['project-admission.json'])
    np.testing.assert_allclose(lumped.sum()*1e-6, native_admission['volume_m3'], rtol=3e-11, atol=1e-14)
    assert np.all(lumped[selected] > 0)
    names = {p['label']: p['name'] for p in ports}
    strata = [{'outlet_label': int(label), 'source_name': names[label], 'interior_population': int(count),
               'selected_nodes': int(quota), 'inclusion_probability': float(quota/count),
               'previous_sample_nodes': int(np.count_nonzero(owner[old_sample] == label))}
              for label, count, quota in zip(outlet_labels, counts, quotas, strict=True)]
    np.savez_compressed(out/'sampling.npz', volume_node_ids=selected, inclusion_probability=probability,
                        owner_outlet_label=owner, interior_nodes=interior,
                        full_nodal_volume_source_cubed=lumped)
    plan = {'schema': 'hemo-coronary-stratified-sample-v1', 'case': prep['case'],
            'source_sha256': sources, 'input_sha256': dict(inputs), 'strata': strata,
            'sample_count': len(selected), 'minimum_per_stratum': 32, 'seed': 20261092,
            'population': 'all volume vertices absent from the complete exterior boundary',
            'stratification': 'nearest outflow port by native tetrahedral-edge distance; ties choose lower port label',
            'allocation': 'minimum plus integer largest remainders proportional to remaining stratum capacity',
            'global_quadrature': 'sampled lumped nodal volumes divided by inclusion probability, then self-normalized',
            'sampling_sha256': sha(out/'sampling.npz'), 'target_arrays_loaded': False,
            'boundary_traces_loaded': False, 'source_labels_independently_verified': False,
            'sample_accuracy_certified': False, 'evaluation_assets_loaded': False}
    save(out/'sampling-contract.json', plan)
    groups = [{'label': p['label'], 'vertices': np.unique(faces[labels == p['label']]).tolist()} for p in ports]
    groups.append({'label': 0, 'vertices': selected.tolist()})
    save(out/'native-request.json', {'schema': 'hemo-volume-geodesic-reference-v1',
         'source_units_status': 'declared_unverified', 'metres_per_source_unit': .01,
         'selected_vertices': selected.tolist(), 'groups': groups})
    command = [str(BINARY), str(ROOT/'result-geometry.vtu'), str(out/'native-request.json'), str(out/'native')]
    began = time.monotonic()
    with (out/'native.stdout').open('x') as o, (out/'native.stderr').open('x') as e:
        result = subprocess.run(command, stdout=o, stderr=e)
    assert result.returncode == 0
    native_receipt = {'command': command, 'exit_code': result.returncode,
                      'binary_sha256': sha(BINARY), 'wall_seconds': time.monotonic()-began}
    native = json.loads((out/'native/reference.json').read_text())
    assert not native['field_arrays_decoded'] and not native['boundary_traces_loaded']
    invariant = ['positions.f64', 'offsets.u64', 'neighbours.u32', 'lengths.f64']
    invariant += [f"group-{p['label']}-{kind}" for p in ports
                  for kind in ['distances.f64', 'sources.u32', 'predecessors.u32']]
    for name in invariant:
        bind(BASE/'native-0'/name, audit['output_sha256']['native-0/'+name])
        assert sha(out/'native'/name) == inputs[str(BASE/'native-0'/name)], name
    distances, gradients = [], []
    for p in ports:
        distances.append(np.fromfile(out/'native'/f"group-{p['label']}-distances.f64", dtype='<f8')[selected])
        gradients.append(np.fromfile(out/'native'/f"group-{p['label']}-gradients.f64", dtype='<f8').reshape(-1, 3))
    gradient = np.stack(gradients, axis=1); magnitude = np.linalg.norm(gradient, axis=2, keepdims=True)
    direction = np.divide(gradient, magnitude, out=np.zeros_like(gradient), where=magnitude > 0)
    positions_m = points*.01
    wall_nodes = np.unique(faces[labels == prep['wall_label']])
    wall_distance, nearest = cKDTree(positions_m[wall_nodes]).query(positions_m[selected], k=1, workers=1)
    assert np.all(wall_distance > 0)
    geometry = {'positions_m': positions_m[selected], 'volume_node_ids': selected,
                'mesh_edges': np.fromfile(out/'native/quotient.u32', dtype='<u4').reshape(-1, 2),
                'integration_weight_m3': lumped[selected]*1e-6/probability,
                'port_labels': np.array([p['label'] for p in ports], dtype=np.uint32),
                'port_positions_m': np.array([p['centroid_source'] for p in ports])*.01,
                'port_normals': np.array([p['normal'] for p in ports]),
                'port_area_m2': np.array([p['area_source_squared'] for p in ports])*1e-4,
                'port_is_inlet': np.array([p['is_inlet'] for p in ports]),
                'port_distance_m': np.stack(distances, axis=1), 'port_gradient_direction': direction,
                'nearest_wall_vertex_distance_m': wall_distance,
                'nearest_wall_vertex_direction': (positions_m[selected]-positions_m[wall_nodes[nearest]])/wall_distance[:, None],
                'source_step_interval': np.array(prep['source_step_interval'])}
    Geometry(geometry)
    np.savez_compressed(out/'geometry.npz', **geometry)
    regional_weights = np.array([geometry['integration_weight_m3']*(owner[selected] == label)
                                 for label in outlet_labels])
    np.savez_compressed(out/'regions.npz', weights=regional_weights, volume_node_ids=selected,
                        names=np.array([f'outlet_geodesic_{label}_{names[label]}' for label in outlet_labels]))
    save(out/'geometry-contract.json', {'schema': 'hemo-coronary-geometry-features-v1',
         'input_sha256': dict(inputs), 'source_sha256': sources,
         'sampling_contract_sha256': sha(out/'sampling-contract.json'), 'native': native_receipt,
         'native_invariant_files_exact': len(invariant), 'geometry_sha256': sha(out/'geometry.npz'),
         'regions_sha256': sha(out/'regions.npz'), 'target_arrays_loaded': False,
         'boundary_traces_loaded': False, 'source_units_status': 'declared_unverified',
         'regional_labels_anatomically_verified': False})
    print('Geometry, stratified selection and regions frozen before target reads', flush=True)

    acquisition_path = ROOT.parent/'assets/acquisition.json'; bind(acquisition_path)
    acquisition = json.loads(acquisition_path.read_text())
    asset = next(x for x in acquisition['assets'] if Path(x['path']).name.endswith('_3D_RIGID_VTU.zip'))
    assert asset['completed'] and asset['zip_crc_verified']; bind(asset['path'], asset['sha256'])
    source_steps = np.arange(10020, 11021, 5)
    keys = [('PointData', prefix+str(step)) for step in source_steps for prefix in ['pressure_', 'velocity_']]
    fields, waiting = [], {}
    with zipfile.ZipFile(asset['path']) as archive:
        members = archive.infolist(); assert len(members) == 1
        with archive.open(members[0]) as stream:
            reader = StreamVtk(stream, members[0].file_size)
            assert (reader.points, reader.cells) == (n, len(cells))
            for key, value in reader.arrays(keys):
                kind, step = key[1].split('_', 1)
                assert int(step) == source_steps[len(fields)]
                waiting[kind] = value[selected].astype(np.float64)
                if len(waiting) == 2:
                    fields.append(np.column_stack([waiting['velocity'], waiting['pressure']])*[.01, .01, .01, .1])
                    waiting.clear()
                    if len(fields) % 50 == 0:
                        print('Stratified target frames decoded:', len(fields), flush=True)
            stream_record = reader.finish()
    assert not waiting and len(fields) == 201
    fields = np.array(fields); assert fields.shape == (201, 2048, 4) and np.isfinite(fields).all()
    bind(ROOT/'native-fields.json', prep['output_sha256']['native-fields.json'])
    witness = json.loads((ROOT/'native-fields.json').read_text())
    for array in witness['point_arrays']:
        path = Path(array['path']); bind(path, prep['output_sha256'][path.name])
        native_values = np.fromfile(path, dtype='<f8').reshape(n, array['components'])
        frame = int(np.flatnonzero(source_steps == int(array['name'].split('_')[1]))[0])
        actual = fields[frame, :, :3] if array['components'] == 3 else fields[frame, :, 3:]
        np.testing.assert_array_equal(actual, native_values[selected]*(.01 if array['components'] == 3 else .1))
    np.savez_compressed(out/'targets.npz', fields_declared_si=fields,
                        source_steps=source_steps, volume_node_ids=selected)
    bind(ROOT/'conditions.npz', prep['output_sha256']['conditions.npz'])
    with np.load(ROOT/'conditions.npz', allow_pickle=False) as condition:
        np.savez_compressed(out/'conditions.npz',
            inlet_outward_flow_m3_s=condition['inlet_outward_flow_source']*1e-6,
            outlet_pressure_pa=condition['outlet_pressure_source']*.1,
            outlet_labels=outlet_labels, source_steps=source_steps)
    assert all(sha(p) == digest for p, digest in sources.items())
    report = {'schema': SCHEMA, 'case': prep['case'], 'split': 'train', 'source_sha256': sources,
              'input_sha256': inputs, 'source_units_status': 'declared_unverified',
              'sampling_contract_sha256': sha(out/'sampling-contract.json'),
              'geometry_contract_sha256': sha(out/'geometry-contract.json'),
              'sampled_nodes': len(selected), 'ports': len(ports), 'regions': len(strata),
              'source_steps': source_steps.tolist(), 'stream': stream_record,
              'native_sampled_field_witnesses_exact': 6, 'native_geodesic': native_receipt,
              'existing_training_manifest_changed': False, 'regional_labels_anatomically_verified': False,
              'physical_units_verified': False, 'timestamps_verified': False,
              'evaluation_assets_loaded': False, 'scientific_acceptance': False,
              'full_system_complete': False, 'wall_seconds': time.monotonic()-start,
              'output_sha256': {str(p.relative_to(out)): sha(p) for p in sorted(out.rglob('*')) if p.is_file()}}
    save(out/'preparation.json', report)
    case = load_case(out, with_training_targets=True)
    assert len(case['regions']) == 25 and case['truth'].shape == (201, 2048, 4)
    print(json.dumps({k: report[k] for k in ['sampled_nodes', 'ports', 'regions', 'wall_seconds']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    prepare(parser.parse_args().output)
