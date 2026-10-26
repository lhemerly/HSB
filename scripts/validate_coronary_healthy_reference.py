#!/usr/bin/env python3
"""Audit healthy reference artifacts with independent native volume/port witnesses.

All 201 prepared frames are checked for shape, finite values and conditioning
separation. Six full-volume arrays and three complete port/sample snapshots are
checked natively. This is reference preparation, not model or clinical acceptance.
"""
import argparse
import hashlib
import json
from pathlib import Path
import re
import shutil
import subprocess
import time
import xml.etree.ElementTree as ET
import zipfile

import numpy as np


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def save(path, value):
    with path.open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')


def audit(root, out, admission_binary, boundary_binaries):
    out.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    sources = [Path(__file__), Path('crates/hemo-fields/examples/volume_admission_reference.rs'),
               Path('crates/hemo-fields/examples/volume_boundary_reference.rs')]
    source_hashes = {str(p): sha(p) for p in sources}
    (out/'sources').mkdir()
    for p in sources:
        shutil.copyfile(p, out/'sources'/p.name)
    prep_path = root/'preparation.json'; preparation_digest = sha(prep_path)
    prep = json.loads(prep_path.read_text())
    assert prep['schema'] == 'hemo-coronary-healthy-reference-v1' and prep['case'] == '0066_H_CORO_H'
    assert not prep['scientific_acceptance'] and not prep['evaluation_assets_loaded']
    assert not prep['physical_units_verified'] and not prep['timestamps_verified']
    assert not prep['existing_training_manifest_changed']
    for path, digest in prep['source_sha256'].items():
        assert sha(path) == digest and sha(root/'sources'/Path(path).name) == digest
    for name, digest in prep['output_sha256'].items():
        assert Path(name).name == name and sha(root/name) == digest
    assert (prep['points'], prep['tetrahedra'], prep['boundary_faces'], prep['snapshots']) == (701795, 3831813, 221382, 201)
    for receipt in [prep['project_native'], prep['result_native'], prep['field_native']]:
        assert receipt['exit_code'] == 0 and sha(receipt['command'][0]) == receipt['binary_sha256']
        assert sha(receipt['command'][3]) == receipt['report_sha256']
    checks = ['preparation_source_output_and_binary_hashes']
    commands = []

    def run(name, command, success=True):
        stdout, stderr = out/(name+'.stdout'), out/(name+'.stderr')
        began = time.monotonic()
        with stdout.open('x') as o, stderr.open('x') as e:
            result = subprocess.run(list(map(str, command)), stdout=o, stderr=e)
        commands.append({'name': name, 'command': list(map(str, command)), 'exit_code': result.returncode,
                         'expected_success': success, 'wall_seconds': time.monotonic()-began,
                         'stdout_sha256': sha(stdout), 'stderr_sha256': sha(stderr),
                         'binary_sha256': sha(command[0])})
        assert (result.returncode == 0) == success, name

    with np.load(root/'mesh.npz', allow_pickle=False) as data:
        points, cells, ids, elements, faces, labels, sample_ids = (
            data[name] for name in ['positions', 'cells', 'global_node_ids', 'global_element_ids',
                                    'boundary_faces', 'boundary_labels', 'sampled_interior_nodes'])
    assert points.shape == (701795, 3) and cells.shape == (3831813, 4) and faces.shape == (221382, 3)
    assert np.isfinite(points).all() and len(np.unique(ids)) == len(ids) and len(np.unique(elements)) == len(elements)
    assert np.all(cells < len(points)) and np.all(faces < len(points))
    with np.load(root/'sample.npz', allow_pickle=False) as data:
        sample = {name: data[name] for name in data.files}
    fields = sample['fields_source']; steps = sample['source_steps']; count = len(sample_ids)
    assert fields.shape == (201, count, 4) and count == prep['sampled_interior_nodes']
    assert np.isfinite(fields).all()
    np.testing.assert_array_equal(steps, np.arange(10020, 11021, 5))
    np.testing.assert_array_equal(sample['volume_node_ids'], sample_ids)
    np.testing.assert_array_equal(sample['global_node_ids'], ids[sample_ids])
    np.testing.assert_array_equal(sample['positions_source'], points[sample_ids])
    boundary_nodes = np.unique(faces); interior = np.setdiff1d(np.arange(len(points)), boundary_nodes)
    expected_sample = np.sort(np.random.default_rng(20261026+66).choice(interior, count, replace=False))
    np.testing.assert_array_equal(sample_ids, expected_sample)
    weights = np.zeros(len(points)); total = 0.
    for begin in range(0, len(cells), 50000):
        chunk = cells[begin:begin+50000]; p = points[chunk]
        v = np.abs(np.einsum('ij,ij->i', p[:, 1]-p[:, 0], np.cross(p[:, 2]-p[:, 0], p[:, 3]-p[:, 0])))/6
        assert np.all(v > 0) and np.isfinite(v).all()
        total += v.sum()
        for column in range(4):
            np.add.at(weights, chunk[:, column], v/4)
    np.testing.assert_allclose(weights[sample_ids], sample['nodal_volume_source_cubed'], rtol=3e-12, atol=1e-15)
    admission = json.loads((root/'project-admission.json').read_text())
    np.testing.assert_allclose(total*1e-6, admission['volume_m3'], rtol=3e-11, atol=1e-14)
    checks += ['all_frame_shapes_and_finiteness', 'geometry_only_deterministic_interior_sample', 'independent_lumped_sample_volumes']
    with np.load(root/'boundary_diagnostics.npz', allow_pickle=False) as data:
        flow, pressure = data['outward_flow_source'], data['mean_pressure_source']
    ports = prep['ports']; assert len(ports) == 26
    assert flow.shape == pressure.shape == (201, 26) and np.isfinite(flow).all() and np.isfinite(pressure).all()
    assert sorted(np.unique(labels).tolist()) == sorted([prep['wall_label']]+[p['label'] for p in ports])
    inlet = [i for i, p in enumerate(ports) if p['is_inlet']]; assert len(inlet) == 1
    with np.load(root/'conditions.npz', allow_pickle=False) as data:
        assert set(data.files) == {'inlet_outward_flow_source', 'outlet_pressure_source'}
        np.testing.assert_array_equal(data['inlet_outward_flow_source'], flow[:, inlet[0]])
        np.testing.assert_array_equal(data['outlet_pressure_source'], np.delete(pressure, inlet[0], axis=1))
    checks.append('conditioning_contains_only_inlet_flow_and_outlet_pressures')

    # Copy provenance is checked directly from encoded byte ranges, without
    # calling either numerical reference decoder or the preparation function.
    acquired_path = root.parent/'assets/acquisition.json'
    assert sha(acquired_path) == prep['acquisition_sha256']
    acquired = json.loads(acquired_path.read_text())
    for asset in acquired['assets']:
        assert asset['completed'] and asset['zip_crc_verified'] and sha(asset['path']) == asset['sha256']
    copy = json.loads((root/'native-source-copy.json').read_text())
    assert not copy['numerical_arrays_decoded'] and len(copy['arrays']) == 11
    marker_pattern = rb'<AppendedData\s+encoding="base64"\s*>\s*_'
    compact = root/'native-source.vtu'
    with compact.open('rb') as stream:
        header = stream.read(2_000_000)
    marker = re.search(marker_pattern, header); assert marker is not None
    xml = ET.fromstring(header[:marker.start()]+b'</VTKFile>')
    offsets = {}
    piece = xml.find('./UnstructuredGrid/Piece')
    for section in ['PointData', 'CellData', 'Points', 'Cells']:
        for node in piece.findall(section+'/DataArray'):
            offsets[(section, node.get('Name'))] = int(node.attrib['offset'])
    result_asset = next(a for a in acquired['assets'] if 'svresults' in a['url'])
    with zipfile.ZipFile(result_asset['path']) as archive, compact.open('rb') as copied:
        members = archive.infolist(); assert len(members) == 1
        with archive.open(members[0]) as source:
            header = bytearray()
            while re.search(marker_pattern, header) is None:
                chunk = source.read(65536); assert chunk and len(header)+len(chunk) <= 2_000_000
                header.extend(chunk)
            original_start = re.search(marker_pattern, header).end()
            for item in sorted(copy['arrays'], key=lambda item: item['source_appended_offset']):
                source.seek(original_start+item['source_appended_offset'])
                copied.seek(marker.end()+offsets[(item['section'], item['name'])])
                original_hash, copy_hash = hashlib.sha256(), hashlib.sha256()
                remaining = item['encoded_bytes']
                while remaining:
                    count_bytes = min(4*1024*1024, remaining)
                    a, b = source.read(count_bytes), copied.read(count_bytes)
                    assert len(a) == len(b) == count_bytes and a == b
                    original_hash.update(a); copy_hash.update(b); remaining -= count_bytes
                assert original_hash.hexdigest() == copy_hash.hexdigest() == item['sha256']
            while source.read(4*1024*1024):
                pass
            assert source.tell() == members[0].file_size
    checks.append('eleven_original_encoded_geometry_and_field_arrays_copied_exactly')
    print('Source/artifact identities, sample and original encoded blocks verified', flush=True)

    alternate = out/'native-fields-alternate.json'
    run('alternate-full-fields', [admission_binary, compact, '.01', alternate, root/'native-fields-request.json'])
    native_fields = json.loads(alternate.read_text())
    witnesses = np.load(root/'witness-fields.npz', allow_pickle=False)
    assert len(native_fields['point_arrays']) == len(witnesses.files) == 6
    for item in native_fields['point_arrays']:
        actual = np.fromfile(item['path'], dtype='<f8').reshape(witnesses[item['name']].shape)
        np.testing.assert_array_equal(actual, witnesses[item['name']])
    checks.append('six_full_volume_arrays_exact_on_alternate_toolchain')
    frame_indices = [0, 100, 200]
    for frame in frame_indices:
        suffix = str(steps[frame])
        expected = np.column_stack([witnesses['velocity_'+suffix][sample_ids], witnesses['pressure_'+suffix][sample_ids]])
        np.testing.assert_array_equal(fields[frame], expected)
    witnesses.close()
    request = {'schema': 'hemo-volume-boundary-reference-v1', 'source_units_status': 'declared_unverified',
               'metres_per_source_unit': .01, 'velocity_to_m_s': .01, 'pressure_to_pa': .1,
               'wall_label': prep['wall_label'], 'boundary_faces': np.column_stack([faces, labels]).tolist(),
               'interior_nodes': sample_ids.tolist(), 'snapshots': [
                   {'id': str(steps[i]), 'velocity_array': 'velocity_'+str(steps[i]), 'pressure_array': 'pressure_'+str(steps[i])}
                   for i in frame_indices]}
    request_path = out/'boundary-request.json'; save(request_path, request)
    port_index = {p['label']: i for i, p in enumerate(ports)}
    previous = None; numerical = []
    for version, binary in enumerate(boundary_binaries):
        native_root = out/('boundary-native-'+str(version))
        run('boundary-native-'+str(version), [binary, compact, request_path, native_root])
        native = json.loads((native_root/'reference.json').read_text())
        assert (native['points'], native['tetrahedra'], native['boundary_faces']) == (len(points), len(cells), len(faces))
        np.testing.assert_array_equal(np.fromfile(native_root/'positions.f64', dtype='<f8').reshape(-1, 3), points*.01)
        targets = fields[frame_indices]*np.array([.01, .01, .01, .1])
        np.testing.assert_array_equal(np.fromfile(native_root/'interior-fields.f64', dtype='<f8').reshape(targets.shape), targets)
        assert native['interior_nodes'] == sample_ids.tolist()
        for index, frame in enumerate(frame_indices):
            observation = native['snapshots'][index]
            assert observation['id'] == str(steps[frame]) and len(observation['ports']) == 26
            for port in observation['ports']:
                j = port_index[port['id']]
                expected = [ports[j]['area_source_squared']*1e-4, flow[frame, j]*1e-6, pressure[frame, j]*.1]
                actual = [port['area_m2'], port['outward_flow_m3_s'], port['area_mean_pressure_pa']]
                np.testing.assert_allclose(actual, expected, rtol=3e-11, atol=1e-12)
                numerical.append({'toolchain_index': version, 'source_step': int(steps[frame]), 'port': port['id'],
                                  'absolute_error': np.abs(np.asarray(actual)-expected).tolist()})
            np.testing.assert_allclose(observation['net_outward_flow_m3_s'], prep['diagnostics'][frame]['net_boundary_flow_source']*1e-6,
                                       rtol=3e-11, atol=1e-12)
        if previous is not None:
            assert native == previous[0]
            for name in ['positions.f64', 'cells.u32', 'interior-fields.f64']:
                assert sha(native_root/name) == sha(previous[1]/name)
        previous = (native, native_root)
    checks += ['native_complete_boundary_identity_and_partition', 'three_native_full_port_and_interior_snapshots',
               'native_geometry_samples_and_observations_exact_between_toolchains']
    binary = boundary_binaries[0]
    for name, field, value in [('schema', 'schema', 'invalid'), ('scale', 'velocity_to_m_s', -1),
                               ('snapshots', 'snapshots', request['snapshots']*2)]:
        invalid = dict(request, boundary_faces=[], **{field: value})
        invalid_path = out/('invalid-'+name+'.json'); save(invalid_path, invalid)
        absent = out/('invalid-'+name+'-output')
        run('reject-'+name, [binary, compact, invalid_path, absent], False)
        assert not absent.exists()
        checks.append('native_reject_'+name)
    before = sha(out/'boundary-native-0/reference.json')
    run('reject-existing-output', [binary, compact, request_path, out/'boundary-native-0'], False)
    assert sha(out/'boundary-native-0/reference.json') == before
    checks.append('native_reject_existing_output')
    assert source_hashes == {path: sha(path) for path in source_hashes}
    assert sha(prep_path) == preparation_digest
    for path, digest in prep['source_sha256'].items():
        assert sha(path) == digest
    record = {'schema': 'hemo-coronary-healthy-audit-v1', 'passed': True, 'checks': checks,
              'preparation_path': str(prep_path), 'preparation_sha256': preparation_digest, 'source_sha256': source_hashes,
              'commands': commands, 'port_comparisons': numerical,
              'native_full_volume_field_arrays': 6, 'native_snapshot_indices': frame_indices,
              'all_201_frames_have_native_field_comparison': False,
              'physical_units_verified': False, 'timestamps_verified': False, 'evaluation_assets_loaded': False,
              'scientific_acceptance': False, 'full_system_complete': False,
              'wall_seconds': time.monotonic()-start}
    save(out/'checks.json', record)
    print(json.dumps({'passed': True, 'checks': len(checks), 'native_port_comparisons': len(numerical),
                      'wall_seconds': record['wall_seconds']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--admission-binary', type=Path, required=True)
    parser.add_argument('--boundary-binary', action='append', type=Path, required=True)
    args = parser.parse_args()
    assert len(args.boundary_binary) == 2
    audit(args.root, args.output, args.admission_binary, args.boundary_binary)
