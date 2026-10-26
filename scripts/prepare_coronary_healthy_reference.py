#!/usr/bin/env python3
"""Admit the healthy coronary geometry, then stream all source field snapshots.

Exports a reference sample and boundary traces; does not change any training split,
fit a model, or certify physical units, timestamps or clinical accuracy.
"""
import argparse
import json
from pathlib import Path
import re
import subprocess
import time
import zipfile

import numpy as np

from prepare_coronary_reference import VtkReference, sha
from vtk_inline_reference import InlineVtk
from vtk_stream_reference import StreamVtk, write_geometry, copy_encoded_arrays
from coronary_surface_identity import SurfaceIdentity

ROOT = Path('data/coronary-healthy-validation')
PREFIX = '0066_H_CORO_H/Simulations/0002_0001/'


def save(path, value):
    with path.open('x') as output:
        json.dump(value, output, indent=2, allow_nan=False); output.write('\n')


def read_member(archive, name):
    info = archive.getinfo(name); assert info.file_size < 200_000_000
    raw = archive.read(info); assert len(raw) == info.file_size
    return raw


def decoder(raw):
    return VtkReference(raw) if re.search(rb'<AppendedData\s+encoding="raw"', raw[:2_000_000]) else InlineVtk(raw)


def run_native(binary, source, scale, report, request=None):
    command = [str(binary), str(source), str(scale), str(report)]
    if request is not None:
        command.append(str(request))
    start = time.monotonic()
    with report.with_suffix('.stdout').open('x') as stdout, report.with_suffix('.stderr').open('x') as stderr:
        result = subprocess.run(command, stdout=stdout, stderr=stderr)
    assert result.returncode == 0, ('native admission rejected', str(report))
    return {'command': command, 'exit_code': result.returncode, 'binary_sha256': sha(binary),
            'report_sha256': sha(report), 'wall_seconds': time.monotonic()-start}


def prepare(out, binary, count):
    out.mkdir(parents=True, exist_ok=False); start = time.monotonic()
    sources = {str(Path(__file__)): sha(__file__)}
    for name in ['vtk_stream_reference.py', 'vtk_inline_reference.py', 'prepare_coronary_reference.py',
                 'coronary_surface_identity.py']:
        p = Path(__file__).with_name(name); sources[str(p)] = sha(p)
    (out/'sources').mkdir()
    for p in sources:
        (out/'sources'/Path(p).name).write_bytes(Path(p).read_bytes())
    acquisition = json.loads((ROOT/'assets/acquisition.json').read_text()); assets = acquisition['assets']
    assert len(assets) == 2 and all(a['completed'] and a['zip_crc_verified'] for a in assets)
    for a in assets:
        assert sha(a['path']) == a['sha256']
    project_path = Path(assets[0]['path']); result_path = Path(assets[1]['path'])
    assert project_path.name == '0066_H_CORO_H.zip' and result_path.name == '0066_H_CORO_H_3D_RIGID_VTU.zip'
    project_receipt = run_native(binary, ROOT/'project/mesh.vtu', .01, out/'project-admission.json')
    with zipfile.ZipFile(project_path) as project:
        p, t, ids, element_ids = decoder(read_member(project, PREFIX+'mesh-complete/mesh-complete.mesh.vtu')).geometry()
        assert len(np.unique(element_ids)) == len(element_ids)
        svpre = read_member(project, PREFIX+'0002_0001.svpre').decode()
        solver = read_member(project, PREFIX+'solver.inp').decode()
        (out/'solver.inp').write_text(solver); (out/'0002_0001.svpre').write_text(svpre)
        (out/'README-COPYRIGHT').write_bytes(read_member(project, '0066_H_CORO_H/LICENSE'))
    print('Project admitted and independently decoded', len(p), len(t), flush=True)
    with zipfile.ZipFile(result_path) as archive:
        members = archive.infolist(); assert len(members) == 1
        member = members[0]
        with archive.open(member) as source:
            reader = StreamVtk(source, member.file_size)
            keys = [reader.key('Points'), reader.key('CellData', 'GlobalElementID')]+[reader.key('Cells', k) for k in ['connectivity', 'offsets', 'types']]
            geometry = dict(reader.arrays(keys)); geometry_stream = reader.finish()
            point_key = reader.key('Points'); points, cells = reader.points, reader.cells
            names = [key[1] for key in reader.specs if key[0] == 'PointData']
        assert (points, cells) == (len(p), len(t))
        assert np.array_equal(geometry[point_key], p), 'result/project point order differs'
        result_cells = geometry[('Cells', 'connectivity')].reshape(-1, 4)
        assert np.array_equal(geometry[('Cells', 'offsets')], np.arange(1, len(t)+1)*4)
        assert np.all(geometry[('Cells', 'types')] == 10)
        result_ids = geometry[('CellData', 'GlobalElementID')]
        a, b = np.argsort(element_ids), np.argsort(result_ids)
        assert np.array_equal(element_ids[a], result_ids[b])
        assert np.array_equal(np.sort(t[a], axis=1), np.sort(result_cells[b], axis=1))
        del a, b
        write_geometry(out/'result-geometry.vtu', geometry, points, cells)
        result_receipt = run_native(binary, out/'result-geometry.vtu', .01, out/'result-admission.json')
        del geometry, result_cells, result_ids
        print('Result geometry corresponds exactly and passes native admission', flush=True)

        # Build the independent complete boundary from the admitted project tetrahedra.
        faces = np.concatenate([t[:, [j for j in range(4) if j != i]] for i in range(4)])
        owners = np.tile(np.arange(len(t)), 4); opposite = np.concatenate([t[:, i] for i in range(4)])
        faces.sort(axis=1)
        unique, first, incidence = np.unique(faces, axis=0, return_index=True, return_counts=True)
        assert np.all(incidence <= 2)
        exterior = incidence == 1; boundary = unique[exterior]
        bowner = owners[first[exterior]]; bopp = opposite[first[exterior]]
        del faces, owners, opposite, unique, first, incidence, exterior
        av = np.cross(p[boundary[:, 1]]-p[boundary[:, 0]], p[boundary[:, 2]]-p[boundary[:, 0]])/2
        side = np.einsum('ij,ij->i', av, p[bopp]-p[boundary[:, 0]])
        assert np.all(side != 0); av[side > 0] *= -1; area = np.linalg.norm(av, axis=1)
        assert len(boundary) == json.loads((out/'project-admission.json').read_text())['boundary_faces']
        identity = SurfaceIdentity(p, ids, boundary, element_ids[bowner])
        labels = np.zeros(len(boundary), dtype=np.int32); ports = []; port_nodes = []; identifier_conversions = []
        surface_correspondence = []
        with zipfile.ZipFile(project_path) as project:
            solver_boundary_path = PREFIX+'check/initial.vtp'
            solver_boundary_raw = read_member(project, solver_boundary_path)
            (out/'solver-initial-boundary.vtp').write_bytes(solver_boundary_raw)
            solver_boundary = identity.bind_solver_boundary(*decoder(solver_boundary_raw).geometry())
            solver_boundary.update(source_member=solver_boundary_path,
                                   source_sha256=sha(out/'solver-initial-boundary.vtp'))
            def surface(path):
                assert path.startswith('mesh-complete/') and '..' not in Path(path).parts
                parsed = decoder(read_member(project, PREFIX+path))
                sp, sc, sn, se = parsed.geometry()
                for conversion in getattr(parsed, 'identifier_conversions', []):
                    identifier_conversions.append({'surface': path, **conversion})
                mapped, selected, correspondence = identity.resolve(sp, sc, sn, se)
                surface_correspondence.append({'surface': path, **correspondence})
                return mapped, selected
            noslip = re.findall(r'^noslip_vtp (\S+)\s*$', svpre, re.M); assert len(noslip) == 1
            wall_nodes, wall_faces = surface(noslip[0])
            wall = np.zeros(len(boundary), dtype=bool); wall[wall_faces] = True
            assigned = np.zeros(len(boundary), dtype=bool)
            for path, label in re.findall(r'^set_surface_id_vtp (\S+) (\d+)\s*$', svpre, re.M):
                mapped, selected = surface(path); label = int(label)
                if len(selected) == len(boundary):
                    assert not np.any(labels); labels[selected] = label; continue
                assert not np.any(wall[selected]) and not np.any(assigned[selected]); assigned[selected] = True
                labels[selected] = label; name = Path(path).stem
                normal = av[selected].sum(axis=0); normal /= np.linalg.norm(normal)
                ports.append({'label': label, 'name': name, 'is_inlet': name == 'inflow',
                              'area_source_squared': float(area[selected].sum()),
                              'centroid_source': np.average(p[boundary[selected]].mean(axis=1), axis=0, weights=area[selected]).tolist(),
                              'normal': normal.tolist(), 'faces': len(selected), 'vertices': len(mapped)})
                port_nodes.append(mapped)
        assert np.all(labels > 0) and np.array_equal(~assigned, wall)
        assert len(ports) == 26 and sum(port['is_inlet'] for port in ports) == 1
        wall_labels = np.unique(labels[wall_faces]); assert len(wall_labels) == 1
        is_boundary = np.zeros(len(p), dtype=bool); is_boundary[np.unique(boundary)] = True
        interior = np.flatnonzero(~is_boundary); assert len(interior) > count
        selected = np.sort(np.random.default_rng(20261026+66).choice(interior, count, replace=False))
        volume = np.abs(np.linalg.det(p[t[:, 1:]]-p[t[:, :1]]))/6
        assert np.all(volume > 0) and np.isfinite(volume).all()
        nodal_volume = np.zeros(len(p)); np.add.at(nodal_volume, t.ravel(), np.repeat(volume/4, 4))
        native = json.loads((out/'project-admission.json').read_text())
        np.testing.assert_allclose(volume.sum()*1e-6, native['volume_m3'], rtol=3e-11, atol=1e-14)
        np.testing.assert_allclose(area.sum()*1e-4, native['boundary_area_m2'], rtol=3e-11, atol=1e-14)
        np.savez_compressed(out/'mesh.npz', positions=p, cells=t, global_node_ids=ids, global_element_ids=element_ids,
                            boundary_faces=boundary, boundary_labels=labels, boundary_owner_cells=bowner,
                            boundary_area_vectors=av, sampled_interior_nodes=selected)
        suffixes = sorted(re.fullmatch(r'pressure_(\d+)', n).group(1) for n in names if re.fullmatch(r'pressure_(\d+)', n))
        assert len(suffixes) == 201 and all('velocity_'+s in names for s in suffixes)
        steps = np.array([int(s) for s in suffixes]); assert np.all(np.diff(steps) == 5)
        dt = float(re.search(r'^Time Step Size:\s*(\S+)', solver, re.M).group(1)); assert dt == .001
        save(out/'field-contract.json', {'schema': 'hemo-coronary-healthy-field-contract-v1',
             'case': '0066_H_CORO_H', 'split': 'training_candidate', 'source_steps': steps.tolist(),
             'sampled_nodes': count, 'sample_seed': 20261026+66,
             'selection': 'all 201 published pressure/velocity snapshots; geometry-only deterministic interior sample',
             'native_comparison_steps': [suffixes[0], suffixes[len(suffixes)//2], suffixes[-1]],
             'existing_training_manifest_changed': False, 'reserved_evaluation_acquired': False,
             'physical_units_verified': False, 'timestamps_verified': False})
        print('Boundary partition verified; decoding all 201 snapshot pairs', flush=True)
        fields = []; traces = []; diagnostics = []; witnesses = {}
        witness_suffixes = {suffixes[0], suffixes[len(suffixes)//2], suffixes[-1]}
        field_keys = [('PointData', prefix+s) for s in suffixes for prefix in ['pressure_', 'velocity_']]
        waiting = {}; completed = []
        with archive.open(member) as source:
            reader = StreamVtk(source, member.file_size)
            assert sorted(field_keys, key=lambda k: reader.specs[k]['offset']) == field_keys
            for key, value in reader.arrays(field_keys):
                kind, suffix = key[1].split('_', 1); waiting[kind] = value
                if suffix in witness_suffixes:
                    witnesses[key[1]] = value
                if len(waiting) != 2:
                    continue
                assert suffix == suffixes[len(completed)]
                velocity = waiting['velocity'].astype(np.float64); pressure = waiting['pressure'].astype(np.float64)
                assert velocity.shape == (len(p), 3) and pressure.shape == (len(p),)
                fields.append(np.column_stack((velocity[selected], pressure[selected])))
                flux = np.einsum('ij,ij->i', velocity[boundary].mean(axis=1), av)
                face_pressure = pressure[boundary].mean(axis=1)
                row = []
                for port in ports:
                    mask = labels == port['label']
                    row.append([float(flux[mask].sum()), float(np.average(face_pressure[mask], weights=area[mask]))])
                traces.append(row); completed.append(suffix)
                diagnostics.append({'source_step': int(suffix), 'net_boundary_flow_source': float(flux.sum()),
                                    'wall_maximum_speed_source': float(np.linalg.norm(velocity[wall_nodes], axis=1).max()),
                                    'pressure_minimum_source': float(pressure.min()), 'pressure_maximum_source': float(pressure.max())})
                waiting.clear()
                if len(completed)%50 == 0:
                    print('Decoded snapshot pairs', len(completed), flush=True)
            field_stream = reader.finish()
        assert not waiting and completed == suffixes
        traces = np.asarray(traces); inlet = next(i for i, port in enumerate(ports) if port['is_inlet'])
        np.savez_compressed(out/'sample.npz', positions_source=p[selected], volume_node_ids=selected,
                            global_node_ids=ids[selected], nodal_volume_source_cubed=nodal_volume[selected],
                            fields_source=np.stack(fields), source_steps=steps, source_step_interval=np.array(dt*5))
        np.savez_compressed(out/'conditions.npz', inlet_outward_flow_source=traces[:, inlet, 0],
                            outlet_pressure_source=np.delete(traces[:, :, 1], inlet, axis=1))
        np.savez_compressed(out/'boundary_diagnostics.npz', outward_flow_source=traces[:, :, 0], mean_pressure_source=traces[:, :, 1])
        np.savez_compressed(out/'witness-fields.npz', **witnesses)
        # Preserve original encoded field/geometry blocks for an independent native decode.
        with archive.open(member) as source:
            reader = StreamVtk(source, member.file_size)
            copy_keys = keys+[('PointData', name) for name in witnesses]
            copied = copy_encoded_arrays(reader, copy_keys, out/'native-source.vtu')
        save(out/'native-source-copy.json', copied)
        request = {'schema': 'hemo-volume-admission-fields-v1', 'point_arrays': [
            {'name': name, 'components': 3 if name.startswith('velocity_') else 1} for name in witnesses]}
        save(out/'native-fields-request.json', request)
        field_receipt = run_native(binary, out/'native-source.vtu', .01, out/'native-fields.json', out/'native-fields-request.json')
        native = json.loads((out/'native-fields.json').read_text())
        for field in native['point_arrays']:
            value = np.fromfile(field['path'], dtype='<f8').reshape(witnesses[field['name']].shape)
            np.testing.assert_array_equal(value, witnesses[field['name']])
        print('All six full-volume witness arrays match native import exactly', flush=True)
    assert sources == {p: sha(p) for p in sources}
    report = {'schema': 'hemo-coronary-healthy-reference-v1', 'case': '0066_H_CORO_H', 'split': 'training_candidate',
              'source_sha256': sources, 'acquisition_sha256': sha(ROOT/'assets/acquisition.json'),
              'points': len(p), 'tetrahedra': len(t), 'boundary_faces': len(boundary), 'ports': ports,
              'wall_label': int(wall_labels[0]), 'sampled_interior_nodes': count, 'snapshots': len(suffixes),
              'geometry_stream': geometry_stream, 'field_stream': field_stream,
              'project_result_points_exact_in_source_order': True,
              'project_result_cells_exact_by_global_element_id': True, 'result_global_node_ids_available': False,
              'complete_disjoint_boundary_partition': True, 'all_pressure_velocity_fields_finite': True,
              'exact_surface_identifier_conversions': identifier_conversions,
              'exact_solver_boundary_witness': solver_boundary,
              'label_surface_correspondence': surface_correspondence,
              'project_native': project_receipt, 'result_native': result_receipt, 'field_native': field_receipt,
              'native_full_volume_field_arrays_exact': len(witnesses), 'diagnostics': diagnostics,
              'source_step_interval': dt*5, 'physical_units_verified': False, 'timestamps_verified': False,
              'geodesic_features_prepared': False, 'regional_training_selections_prepared': False,
              'existing_training_manifest_changed': False, 'evaluation_assets_loaded': False,
              'scientific_acceptance': False, 'full_system_complete': False,
              'wall_seconds': time.monotonic()-start,
              'output_sha256': {path.name: sha(path) for path in out.iterdir() if path.is_file()}}
    save(out/'preparation.json', report)
    print(json.dumps({k: report[k] for k in ['case', 'points', 'tetrahedra', 'snapshots', 'native_full_volume_field_arrays_exact', 'wall_seconds']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True); parser.add_argument('--binary', type=Path, required=True)
    parser.add_argument('--nodes', type=int, default=2048)
    args = parser.parse_args(); assert 128 <= args.nodes <= 8192
    prepare(args.output, args.binary, args.nodes)
