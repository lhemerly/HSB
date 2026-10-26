#!/usr/bin/env python3
"""Independent geometry-only audit of native tetrahedral-edge distances.

Uses the frozen healthy reference geometry, never its CFD arrays or traces.
SciPy distances, predecessor certificates, NumPy least-squares gradients and
independently reconstructed edge/quotient topology validate both native builds.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time

import numpy as np
import scipy
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def save(path, obj):
    with path.open('x') as stream:
        json.dump(obj, stream, indent=2, allow_nan=False)
        stream.write('\n')


def audit(root, out, binaries):
    out.mkdir(parents=True, exist_ok=False)
    start = time.monotonic()
    sources = [Path(__file__), Path('crates/hemo-geom/src/geodesic.rs'),
               Path('crates/hemo-fields/examples/volume_geodesic_reference.rs')]
    source_hashes = {str(p): sha(p) for p in sources}
    (out/'sources').mkdir()
    for p in sources:
        shutil.copyfile(p, out/'sources'/p.name)
    prep_path = root/'preparation.json'
    input_hashes = {str(prep_path): sha(prep_path)}
    prep = json.loads(prep_path.read_text())
    assert prep['case'] == '0066_H_CORO_H' and prep['exact_solver_boundary_witness']
    for name in ['mesh.npz', 'result-geometry.vtu']:
        digest = sha(root/name)
        assert digest == prep['output_sha256'][name]
        input_hashes[str(root/name)] = digest
    with np.load(root/'mesh.npz', allow_pickle=False) as data:
        points, cells, faces, labels, selected = [data[k] for k in [
            'positions', 'cells', 'boundary_faces', 'boundary_labels', 'sampled_interior_nodes']]
    points = points.astype(np.float64)*0.01
    n = len(points)
    assert (n, len(cells), len(faces), len(selected)) == (701795, 3831813, 221382, 2048)
    assert np.all(selected[1:] > selected[:-1])
    port_labels = sorted(int(i) for i in np.unique(labels) if i != prep['wall_label'])
    groups = [{'label': label, 'vertices': np.unique(faces[labels == label]).tolist()}
              for label in port_labels]
    groups.append({'label': 0, 'vertices': selected.tolist()})
    request = {'schema': 'hemo-volume-geodesic-reference-v1',
               'source_units_status': 'declared_unverified', 'metres_per_source_unit': .01,
               'selected_vertices': selected.tolist(), 'groups': groups}
    save(out/'request.json', request)
    reverse = dict(request, groups=[dict(g, vertices=g['vertices'][::-1]) for g in groups])
    save(out/'request-reversed.json', reverse)
    commands = []

    def run(name, command, success=True):
        began = time.monotonic()
        stdout, stderr = out/(name+'.stdout'), out/(name+'.stderr')
        with stdout.open('x') as o, stderr.open('x') as e:
            result = subprocess.run(list(map(str, command)), stdout=o, stderr=e)
        commands.append({'name': name, 'command': list(map(str, command)),
                         'exit_code': result.returncode, 'expected_success': success,
                         'wall_seconds': time.monotonic()-began,
                         'stdout_sha256': sha(stdout), 'stderr_sha256': sha(stderr),
                         'binary_sha256': sha(command[0])})
        assert (result.returncode == 0) == success, name

    reports = []
    for i, binary in enumerate(binaries):
        run('native-'+str(i), [binary, root/'result-geometry.vtu',
                              out/('request.json' if i == 0 else 'request-reversed.json'),
                              out/('native-'+str(i))])
        reports.append(json.loads((out/f'native-{i}/reference.json').read_text()))
        print('Native geometry queries complete:', i, flush=True)
    base = out/'native-0'
    files = sorted(p.name for p in base.iterdir() if p.name != 'reference.json')
    for name in files:
        assert sha(base/name) == sha(out/'native-1'/name), name
    for report in reports:
        assert report['vertices'] == n and report['cells'] == len(cells)
        assert not report['field_arrays_decoded'] and not report['boundary_traces_loaded']
        assert not report['physical_units_verified'] and not report['scientific_acceptance']
    checks = ['pinned_geometry_inputs', 'native_cross_toolchain_and_seed_permutation_exact']
    offsets = np.fromfile(base/'offsets.u64', dtype='<u8').astype(np.int64)
    neighbours = np.fromfile(base/'neighbours.u32', dtype='<u4')
    lengths = np.fromfile(base/'lengths.f64', dtype='<f8')
    np.testing.assert_array_equal(np.fromfile(base/'positions.f64', dtype='<f8').reshape(-1, 3), points)
    assert len(offsets) == n+1 and offsets[0] == 0 and offsets[-1] == len(neighbours) == len(lengths)
    assert np.all(np.diff(offsets) > 0) and np.all(lengths > 0) and np.isfinite(lengths).all()
    # Integer edge keys avoid a second full two-column sort or native CSR reuse.
    keys = np.empty(len(cells)*6, dtype=np.uint64)
    index = 0
    for i in range(4):
        for j in range(i+1, 4):
            a, b = cells[:, i].astype(np.uint64), cells[:, j].astype(np.uint64)
            keys[index:index+len(cells)] = np.minimum(a, b)*n + np.maximum(a, b)
            index += len(cells)
    keys = np.unique(keys)
    a, b = keys//n, keys % n
    directed = np.sort(np.concatenate([a*n+b, b*n+a]))
    rows = np.repeat(np.arange(n, dtype=np.uint64), np.diff(offsets))
    np.testing.assert_array_equal(rows*n+neighbours, directed)
    max_edge_error = 0.
    for begin in range(0, len(lengths), 200000):
        end = begin+200000
        delta = points[rows[begin:end]]-points[neighbours[begin:end]]
        expected = np.sqrt(np.sum(delta*delta, axis=1))
        max_edge_error = max(max_edge_error, float(np.max(np.abs(expected-lengths[begin:end]))))
        np.testing.assert_allclose(lengths[begin:end], expected, rtol=3e-15, atol=1e-18)
    checks += ['exact_independent_tetrahedral_edge_topology', 'independent_si_edge_lengths']
    del keys, a, b, directed
    graph = csr_matrix((lengths, neighbours.astype(np.int32), offsets.astype(np.int32)), shape=(n, n))
    metrics, feature_distance, feature_gradient = [], [], []
    for group in groups:
        label = group['label']; seeds = np.array(group['vertices'], dtype=np.uint32)
        distance = np.fromfile(base/f'group-{label}-distances.f64', dtype='<f8')
        source = np.fromfile(base/f'group-{label}-sources.u32', dtype='<u4')
        parent = np.fromfile(base/f'group-{label}-predecessors.u32', dtype='<u4')
        gradient = np.fromfile(base/f'group-{label}-gradients.f64', dtype='<f8').reshape(-1, 3)
        reference = dijkstra(graph, indices=seeds, min_only=True)
        assert np.isfinite(distance).all() and np.all(distance >= 0)
        np.testing.assert_allclose(distance, reference, rtol=3e-13, atol=2e-15)
        np.testing.assert_array_equal(np.flatnonzero(parent == 2**32-1), np.sort(seeds))
        np.testing.assert_array_equal(source[seeds], seeds)
        np.testing.assert_array_equal(distance[seeds], 0)
        assert np.isin(source, seeds).all()
        nonseed = np.flatnonzero(parent != 2**32-1)
        p = parent[nonseed]
        assert np.all(p < n) and np.all(distance[p] < distance[nonseed])
        np.testing.assert_array_equal(source[nonseed], source[p])
        # CSR neighbours are sorted: locate each predecessor edge independently.
        directed_keys = rows*n+neighbours
        sought = nonseed.astype(np.uint64)*n+p
        edge = np.searchsorted(directed_keys, sought)
        assert np.all(edge < len(directed_keys))
        np.testing.assert_array_equal(directed_keys[edge], sought)
        np.testing.assert_array_equal(distance[p]+lengths[edge], distance[nonseed])
        del directed_keys
        # Strictly decreasing distance, inherited source and seed termination
        # certify every chain without walking hundreds of millions of links.
        expected_gradients = []
        for node in selected:
            sl = slice(offsets[node], offsets[node+1]); adjacent = neighbours[sl]
            unit = (points[adjacent]-points[node])/lengths[sl, None]
            slope = (distance[adjacent]-distance[node])/lengths[sl]
            expected_gradients.append(np.linalg.lstsq(unit, slope, rcond=None)[0])
        expected_gradients = np.array(expected_gradients)
        np.testing.assert_allclose(gradient, expected_gradients, rtol=2e-10, atol=2e-11)
        native = next(g for g in reports[0]['groups'] if g['label'] == label)
        assert native['edge_visits'] == len(neighbours) and native['reachable_vertices'] == n
        assert native['maximum_queue_vertices'] <= n
        metrics.append({'label': label, 'sources': len(seeds),
                        'maximum_distance_error_m': float(np.max(np.abs(distance-reference))),
                        'maximum_gradient_error': float(np.max(np.abs(gradient-expected_gradients))),
                        'all_predecessors_certified': True})
        if label:
            feature_distance.append(distance[selected]); feature_gradient.append(gradient)
        else:
            np.testing.assert_array_equal(np.fromfile(base/'assignments.u32', dtype='<u4'), source)
        print('Independent distance/gradient certificates:', label, flush=True)
    checks += ['all_27_scipy_multisource_distances', 'all_vertex_predecessor_certificates',
               'all_27_sampled_numpy_lstsq_gradients', 'native_queue_and_visit_bounds']
    assignments = np.fromfile(base/'assignments.u32', dtype='<u4')
    slot = np.full(n, -1, dtype=np.int32); slot[selected] = np.arange(len(selected))
    owner = slot[assignments]; assert np.all(owner >= 0)
    quotient_keys = owner[rows].astype(np.int64)*len(selected)+owner[neighbours]
    quotient_keys = np.unique(quotient_keys[owner[rows] != owner[neighbours]])
    expected = np.stack([quotient_keys//len(selected), quotient_keys % len(selected)], axis=1)
    quotient = np.fromfile(base/'quotient.u32', dtype='<u4').reshape(-1, 2)
    np.testing.assert_array_equal(quotient, expected)
    checks.append('exact_independent_mesh_voronoi_quotient')
    dist = np.stack(feature_distance, axis=1)
    grad = np.stack(feature_gradient, axis=1)
    norm = np.linalg.norm(grad, axis=-1, keepdims=True)
    direction = np.divide(grad, norm, out=np.zeros_like(grad), where=norm > 0)
    np.savez_compressed(out/'features.npz', volume_node_ids=selected, port_labels=port_labels,
                        port_distance_m=dist, port_distance_gradient=grad,
                        port_distance_gradient_direction=direction, quotient_edges=quotient)
    # Request guards should fail before loading even a nonexistent input.
    bad = [('schema', dict(request, schema='bad')),
           ('scale', dict(request, metres_per_source_unit=-1)),
           ('duplicate_labels', dict(request, groups=[groups[0], groups[0]])),
           ('duplicate_selection', dict(request, selected_vertices=[0, 0])),
           ('empty_sources', dict(request, groups=[{'label': 2, 'vertices': []}]))]
    for name, item in bad:
        path = out/('invalid-'+name+'.json'); save(path, item)
        run('reject-'+name, [binaries[0], 'nonexistent.vtu', path, out/('invalid-'+name)], False)
        assert not (out/('invalid-'+name)).exists()
        assert 'invalid geodesic reference request' in (out/('reject-'+name+'.stderr')).read_text()
    run('reject-existing-output', [binaries[0], 'nonexistent.vtu', out/'request.json', base], False)
    assert 'output must not exist' in (out/'reject-existing-output.stderr').read_text()
    checks.append('six_reference_request_and_output_guards')
    for path, digest in source_hashes.items(): assert sha(path) == digest
    for path, digest in input_hashes.items(): assert sha(path) == digest
    result = {'schema': 'hemo-native-geodesic-audit-v1', 'passed': True,
              'source_sha256': source_hashes, 'input_sha256': input_hashes,
              'commands': commands, 'checks': checks, 'group_metrics': metrics,
              'vertices': n, 'tetrahedra': len(cells), 'directed_edges': len(lengths),
              'ports': len(port_labels), 'sampled_vertices': len(selected),
              'quotient_directed_edges': len(quotient), 'maximum_edge_error_m': max_edge_error,
              'native_binary_files_exact': len(files), 'numpy': np.__version__, 'scipy': scipy.__version__,
              'wall_seconds': time.monotonic()-start, 'geometry_only': True,
              'field_arrays_loaded': False, 'boundary_traces_loaded': False,
              'training_adapter_complete': False, 'regional_selections_prepared': False,
              'evaluation_assets_loaded': False, 'physical_units_verified': False,
              'scientific_acceptance': False, 'full_system_complete': False,
              'output_sha256': {str(p.relative_to(out)): sha(p) for p in sorted(out.rglob('*')) if p.is_file()}}
    save(out/'checks.json', result)
    print(json.dumps({k: result[k] for k in ['passed', 'vertices', 'directed_edges', 'ports', 'wall_seconds']}))


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--root', type=Path, default=Path('data/coronary-healthy-validation/prepared-v5'))
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--binary', type=Path, action='append', required=True)
    args = parser.parse_args()
    assert len(args.binary) == 2
    audit(args.root, args.output, args.binary)
