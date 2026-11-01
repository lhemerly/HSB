#!/usr/bin/env python3
"""Explicit image-grid conditioning for a mask-derived TetGen research mesh."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import re

import numpy as np

from audit_tetgen_surface import points, rows


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source(path):
    data = list(rows(path))
    it = iter(data)
    vertices = points(it, next(it))
    tail = list(it)
    return vertices, tail


def prepare(args):
    original, tail = source(args.source)
    records = [args.segmentation / n for n in ('import.json', 'segmentation.json') if (args.segmentation / n).is_file()]
    if len(records) != 1:
        raise ValueError('one segmentation receipt is required')
    receipt = json.loads(records[0].read_text())
    mask = args.segmentation / 'mask.nrrd'
    if sha(mask) != receipt['mask']['sha256']:
        raise ValueError('mask hash differs from segmentation receipt')
    header = mask.read_bytes().split(b'\n\n', 1)[0].decode('ascii').splitlines()
    fields = dict(line.split(': ', 1) for line in header[1:] if ': ' in line and not line.startswith('#'))
    if fields.get('space') != 'left-posterior-superior' or fields.get('space units') != '"mm" "mm" "mm"':
        raise ValueError('expected LPS millimetre mask geometry')
    numbers = lambda text: np.array([float(x) for x in re.findall(r'[-+]?(?:\d*\.\d+|\d+)(?:[eE][-+]?\d+)?', text)])
    origin = numbers(fields['space origin']) * .001
    axes = numbers(fields['space directions']).reshape(3, 3).T * .001
    dims = np.array([int(x) for x in fields['sizes'].split()])
    if origin.shape != (3,) or not np.isfinite(axes).all() or not np.isfinite(origin).all() or abs(np.linalg.det(axes)) == 0:
        raise ValueError('invalid image affine')
    index = np.linalg.solve(axes, (original - origin).T).T
    recorded_axes = np.asarray(receipt['input'].get('axes_lps_m', receipt['input'].get('axes_m')), dtype=float).T
    if (dims.shape != (3,) or list(dims) != receipt['mask']['dimensions']
            or recorded_axes.shape != (3, 3) or np.max(np.abs(recorded_axes - axes)) > 1e-12
            or np.max(np.abs(np.asarray(receipt['mask']['origin_lps_m']) - origin)) > 1e-12
            or np.any(index < -.5 - 1e-9) or np.any(index > dims - .5 + 1e-9)):
        raise ValueError('source surface or affine differs from the declared mask grid')
    lattice = np.rint(index * 2)
    maximum_index_error = float(np.abs(lattice / 2 - index).max())
    reconstructed = lattice @ (axes / 2).T + origin
    maximum_world_error = float(np.abs(reconstructed - original).max())
    if maximum_index_error > 1e-9 or maximum_world_error > 1e-12 or len(np.unique(lattice, axis=0)) != len(original):
        raise ValueError('source is not a unique half-voxel lattice within conditioning tolerance')
    os.mkdir(args.output, 0o700)
    normalized = args.output / 'source.smesh'
    with normalized.open('x') as stream:
        stream.write(f'{len(lattice)} 3 0 0\n')
        for i, point in enumerate(lattice):
            stream.write(f'{i} {point[0]:.0f} {point[1]:.0f} {point[2]:.0f}\n')
        for row in tail:
            stream.write(' '.join(row) + '\n')
    transform = {'schema': 'heart-image-grid-conditioning-v1', 'scope': 'research geometry only; image-grid metric changes Delaunay refinement',
                 'source_sha256': sha(args.source), 'mask_sha256': sha(mask), 'segmentation_receipt_sha256': sha(records[0]),
                 'normalized_surface_sha256': sha(normalized), 'world_origin_m': origin.tolist(), 'world_axes_m_per_lattice_unit': (axes / 2).tolist(),
                 'maximum_index_error_voxels': maximum_index_error, 'maximum_reconstruction_component_error_m': maximum_world_error}
    (args.output / 'transform.json').write_text(json.dumps(transform, indent=2, allow_nan=False) + '\n')
    print('Prepared private integer-lattice surface:', args.output)


def restore(args):
    transform = json.loads((args.preparation / 'transform.json').read_text())
    if sha(args.source) != transform['source_sha256'] or sha(args.preparation / 'source.smesh') != transform['normalized_surface_sha256']:
        raise ValueError('conditioning source identity mismatch')
    original, _ = source(args.source)
    normalized_source, _ = source(args.preparation / 'source.smesh')
    node_path = Path(str(args.mesh_prefix) + '.node')
    it = iter(rows(node_path))
    nodes = points(it, next(it))
    if list(it) or len(nodes) < len(original) or not np.array_equal(nodes[:len(original)], normalized_source):
        raise ValueError('TetGen changed or reordered normalized source nodes')
    affine = np.asarray(transform['world_axes_m_per_lattice_unit'], dtype=float)
    origin = np.asarray(transform['world_origin_m'], dtype=float)
    if affine.shape != (3, 3) or origin.shape != (3,) or not np.isfinite(affine).all() or not np.isfinite(origin).all():
        raise ValueError('invalid saved conditioning affine')
    world = nodes @ affine.T + origin
    maximum_original_delta = float(np.abs(world[:len(original)] - original).max())
    if maximum_original_delta > 1e-12 or not np.isfinite(world).all():
        raise ValueError('restored source coordinates differ beyond conditioning tolerance')
    world[:len(original)] = original
    os.mkdir(args.output, 0o700)
    output_node = args.output / 'mesh.node'
    with output_node.open('x') as stream:
        stream.write(f'{len(nodes)} 3 0 0\n')
        for i, point in enumerate(world):
            stream.write(f'{i} {point[0]:.17e} {point[1]:.17e} {point[2]:.17e}\n')
    hashes = {node_path.name: sha(node_path)}
    for suffix in ('.ele', '.face'):
        path = Path(str(args.mesh_prefix) + suffix)
        hashes[path.name] = sha(path)
        with (args.output / ('mesh' + suffix)).open('xb') as stream:
            stream.write(path.read_bytes())
    report = {'schema': 'heart-image-grid-restoration-v1', 'transform_sha256': sha(args.preparation / 'transform.json'),
              'normalized_outputs_sha256': hashes, 'maximum_original_reconstruction_component_error_m': maximum_original_delta,
              'source_coordinates_restored_exactly': True,
              'output_sha256': {path.name: sha(path) for path in args.output.iterdir()},
              'limitations': 'only a coordinate mapping; audit geometry and element quality in physical units before any solver use'}
    (args.output / 'restoration.json').write_text(json.dumps(report, indent=2, allow_nan=False) + '\n')
    print('Restored private physical mesh:', args.output)


def main():
    os.umask(0o077)
    parser = argparse.ArgumentParser(description=__doc__)
    commands = parser.add_subparsers(dest='command', required=True)
    p = commands.add_parser('prepare')
    p.add_argument('--source', required=True, type=Path)
    p.add_argument('--segmentation', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    p = commands.add_parser('restore')
    p.add_argument('--source', required=True, type=Path)
    p.add_argument('--preparation', required=True, type=Path)
    p.add_argument('--mesh-prefix', required=True, type=Path)
    p.add_argument('--output', required=True, type=Path)
    args = parser.parse_args()
    (prepare if args.command == 'prepare' else restore)(args)


if __name__ == '__main__':
    main()
