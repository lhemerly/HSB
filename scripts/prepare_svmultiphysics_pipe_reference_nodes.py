#!/usr/bin/env python3
"""Map pinned pipe reference fields onto original, domain-specific nodes."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output
from vtk_inline_reference import InlineVtk

REFERENCE_SHA = 'b13d09a343a3fd8d033b0e3ecaf2cd94ce68e2ee8665144f7a53cca201db4266'
FIELDS = ('Velocity', 'Pressure', 'FS_Displacement', 'Displacement')


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('source', type=Path, help='acquired upstream case directory')
    parser.add_argument('tetra', type=Path, help='converted tetrahedral directory')
    parser.add_argument('new_mapping', type=Path)
    args = parser.parse_args()
    reference = args.source / 'result_005.vtu'
    if digest(reference) != REFERENCE_SHA:
        raise ValueError('reference hash does not match pinned upstream LFS object')
    reader = InlineVtk(reference.read_bytes())
    ref_points = reader.array('Points').astype(np.float32)
    connectivity = reader.array('Cells', 'connectivity').astype(np.int64)
    domains = reader.array('CellData', 'Domain_ID')
    mesh_ids = reader.array('CellData', 'Mesh_ID')
    types = reader.array('Cells', 'types')
    offsets = reader.array('Cells', 'offsets')
    if (connectivity.size != 1920*8 or domains.shape != (1920,) or mesh_ids.shape != (1920,)
            or not np.array_equal(offsets, 8*np.arange(1,1921)) or not np.all(types == 12)
            or np.any(connectivity < 0) or np.any(connectivity >= len(ref_points))):
        raise ValueError('unexpected upstream reference cell layout')
    ref_cells = connectivity.reshape(-1, 8)
    ref_fields = {name: reader.array('PointData', name) for name in FIELDS}
    if (ref_points.shape != (2541,3) or any(len(field) != len(ref_points) for field in ref_fields.values())
            or not all(np.isfinite(field).all() for field in ref_fields.values())):
        raise ValueError('unexpected upstream reference field layout')
    output = {'schema':'heart-svmultiphysics-pipe-reference-nodes-v1',
        'upstream_commit':'100b5ac4ea54e501e7750efb669339c63963fc14',
        'reference_sha256':REFERENCE_SHA, 'reference_step':5, 'source_timestep':1e-4,
        'physical_units_verified':False, 'heart_solution_compared':False, 'domains':{}}
    for name, domain_id, mesh_id, expected_cells, expected_points in (
            ('fluid',1,0,1600,1869), ('solid',2,1,320,672)):
        source_path = args.source / 'mesh' / name / 'mesh-complete.mesh.vtu'
        source = InlineVtk(source_path.read_bytes())
        points = source.array('Points').astype(float)
        original_cells = source.array('Cells','connectivity').astype(np.int64).reshape(-1,8)
        converted, _ = read_output(args.tetra/(name+'.vtu'))
        if (points.shape != (expected_points,3) or original_cells.shape != (expected_cells,8)
                or len(converted) < len(points) or not np.array_equal(converted[:len(points)], points)):
            raise ValueError('original and converted point ordering mismatch')
        selected = np.flatnonzero(domains == domain_id)
        if len(selected) != expected_cells or not np.all(mesh_ids[selected] == mesh_id):
            raise ValueError('unexpected reference domain assignment')
        indices = np.unique(ref_cells[selected])
        if len(indices) != expected_points:
            raise ValueError('unexpected domain point count')
        lookup = {tuple(ref_points[i]): int(i) for i in indices}
        if len(lookup) != len(indices):
            raise ValueError('ambiguous coordinates within reference domain')
        try:
            mapped = np.asarray([lookup[tuple(p)] for p in points.astype(np.float32)], dtype=np.int64)
        except KeyError as error:
            raise ValueError('original coordinate not found in reference domain') from error
        if len(np.unique(mapped)) != len(mapped):
            raise ValueError('original coordinates do not map one-to-one')
        mapped_cells = {tuple(sorted(map(int, mapped[cell]))) for cell in original_cells}
        reference_cells = {tuple(sorted(map(int, cell))) for cell in ref_cells[selected]}
        if len(mapped_cells) != expected_cells or mapped_cells != reference_cells:
            raise ValueError('reference domain connectivity mismatch')
        output['domains'][name] = {'source_mesh_sha256':digest(source_path),
            'converted_mesh_sha256':digest(args.tetra/(name+'.vtu')),
            'reference_indices':mapped.tolist(),'points':points.tolist(),
            'fields':{field:ref_fields[field][mapped].tolist() for field in FIELDS}}
    with args.new_mapping.open('x') as out:
        json.dump(output, out, sort_keys=True, separators=(',', ':'), allow_nan=False)


if __name__ == '__main__':
    main()
