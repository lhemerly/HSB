#!/usr/bin/env python3
"""Geometry-only distances and local distance gradients for every supplied port.

These descriptors follow the admitted tetrahedral graph. They are not pressure,
velocity, wall normals or a CFD solution. No target or boundary trace is loaded.
"""
import argparse
import json
from pathlib import Path
import shutil
import time

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import dijkstra

from prepare_coronary_reference import sha


def prepare(item, root, output):
    started = time.monotonic()
    folder = root / 'prepared' / item['case']
    report = json.loads((folder / 'preparation.json').read_text())
    assert report['native_geometry_admission']['exit_code'] == 0
    with np.load(folder / 'mesh.npz', allow_pickle=False) as a:
        points, cells = a['positions'], a['cells']
        boundary, labels = a['boundary_faces'], a['boundary_labels']
    with np.load(folder / 'geometry.npz', allow_pickle=False) as a:
        selected = a['volume_node_ids']
        expected_distances = a['port_distance_source']
        inlet = int(np.flatnonzero(a['port_is_inlet'])[0])
    assert len(points) <= 600_000 and len(cells) <= 4_000_000 and len(selected) <= 8192
    assert len(report['ports']) <= 32 and expected_distances.shape == (len(selected), len(report['ports']))
    pairs = np.concatenate([cells[:, [i, j]] for i in range(4) for j in range(i + 1, 4)])
    pairs.sort(axis=1); pairs = np.unique(pairs, axis=0)
    displacement = points[pairs[:, 1]] - points[pairs[:, 0]]
    length = np.linalg.norm(displacement, axis=1)
    assert np.all(length > 0)
    graph = sparse.csr_matrix((np.tile(length, 2),
        (np.concatenate([pairs[:, 0], pairs[:, 1]]), np.concatenate([pairs[:, 1], pairs[:, 0]]))),
        shape=(len(points), len(points)))
    lookup = np.full(len(points), -1, dtype=np.int64)
    lookup[selected] = np.arange(len(selected))
    left, right = lookup[pairs[:, 0]], lookup[pairs[:, 1]]
    local = (left >= 0) | (right >= 0)
    local_pairs = pairs[local]; local_length = length[local]
    unit = displacement[local] / local_length[:, None]
    left, right = left[local], right[local]
    matrix = np.zeros((len(selected), 3, 3))
    for i in range(3):
        for j in range(3):
            products = unit[:, i] * unit[:, j]
            for endpoint in [left, right]:
                mask = endpoint >= 0
                np.add.at(matrix[:, i, j], endpoint[mask], products[mask])
    directions = []; norms = []; distances = []
    for column, port in enumerate(report['ports']):
        nodes = np.unique(boundary[labels == port['label']])
        assert len(nodes) >= 3
        distance = dijkstra(graph, directed=True, indices=nodes, min_only=True)
        assert np.isfinite(distance).all()
        np.testing.assert_array_equal(distance[selected], expected_distances[:, column])
        slope = (distance[local_pairs[:, 1]] - distance[local_pairs[:, 0]]) / local_length
        rhs = np.zeros((len(selected), 3))
        for i in range(3):
            value = unit[:, i] * slope
            for endpoint in [left, right]:
                mask = endpoint >= 0
                np.add.at(rhs[:, i], endpoint[mask], value[mask])
        gradient = np.linalg.solve(matrix, rhs[:, :, None])[:, :, 0]
        magnitude = np.linalg.norm(gradient, axis=1)
        assert np.isfinite(gradient).all() and np.all(magnitude > 1e-12)
        directions.append(gradient / magnitude[:, None])
        norms.append([float(magnitude.min()), float(magnitude.max())])
        distances.append(distance[selected])
    directions = np.stack(directions, axis=1)
    distances = np.stack(distances, axis=1)
    old_path = root / 'directions' / (item['case'] + '.npz')
    with np.load(old_path, allow_pickle=False) as previous:
        # Reducing to incident edges must preserve the earlier all-node solve.
        np.testing.assert_array_equal(directions[:, inlet], previous['inlet_distance_gradient_direction'])
    destination = output / (item['case'] + '.npz')
    np.savez_compressed(destination, port_distance_source=distances,
                        port_distance_gradient_direction=directions,
                        port_labels=np.array([p['label'] for p in report['ports']], dtype=np.uint32),
                        volume_node_ids=selected)
    record = {'schema': 'hemo-coronary-port-geometry-v1', 'case': item['case'],
              'geometry_only': True, 'target_arrays_loaded': False, 'boundary_traces_loaded': False,
              'gradient_convention': 'unit least-squares gradient of graph distance away from each port',
              'input_sha256': {str(folder / name): sha(folder / name)
                               for name in ['mesh.npz', 'geometry.npz', 'preparation.json']},
              'inlet_reference_sha256': sha(old_path), 'inlet_direction_exact': True,
              'all_port_distances_exact': True, 'ports': len(report['ports']),
              'nodes': len(selected), 'per_port_gradient_norm_ranges': norms,
              'output_sha256': sha(destination), 'script_sha256': sha(__file__),
              'physical_units_verified': False, 'scientific_acceptance': False,
              'wall_seconds': time.monotonic() - started}
    destination.with_suffix('.json').write_text(json.dumps(record, indent=2) + '\n')
    print(json.dumps(record), flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--manifest', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text())
    root = Path(manifest['output_root'])
    admission = json.loads((root / 'native/validation.json').read_text())
    assert admission['passed']
    args.output.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(__file__, args.output / 'prepare_script.py')
    for item in manifest['cases']:
        if item['split'] != 'evaluation_reserved':
            prepare(item, root, args.output)


if __name__ == '__main__':
    main()
