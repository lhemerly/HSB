#!/usr/bin/env python3
"""Verify domain-aware upstream reference node mappings and exported fields."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output
from vtk_inline_reference import InlineVtk

SOURCE_SHA = {'fluid':'bff21b54094fe528e6f7cd9b57dafc5863b530e112e08f8a62a04431ec14a7a3',
              'solid':'2527472b08ece18c95175c0661ca838f90ac8b97406d0c1c77459e94df620fe7'}
TETRA_SHA = {'fluid':'96b6d92fa6fb82757c200c24f5419a3fcf485ea9ab457d684d0d92cdb37f405a',
             'solid':'ae3716a13cd7362e93ab43cd586f846c95dbe1a74d88d3cc2919bb720cc5b63e'}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('source', type=Path)
    parser.add_argument('tetra', type=Path)
    parser.add_argument('mapping', type=Path)
    parser.add_argument('new_audit', type=Path)
    args = parser.parse_args()
    raw = args.mapping.read_bytes()
    data = json.loads(raw)
    reference = args.source/'result_005.vtu'
    if (data.get('schema') != 'heart-svmultiphysics-pipe-reference-nodes-v1'
            or data.get('upstream_commit') != '100b5ac4ea54e501e7750efb669339c63963fc14'
            or data.get('reference_sha256') != 'b13d09a343a3fd8d033b0e3ecaf2cd94ce68e2ee8665144f7a53cca201db4266'
            or sha(reference) != data['reference_sha256'] or data.get('reference_step') != 5
            or data.get('source_timestep') != 1e-4 or data.get('physical_units_verified') is not False
            or data.get('heart_solution_compared') is not False or set(data['domains']) != {'fluid','solid'}):
        raise ValueError('invalid reference provenance')
    source = InlineVtk(reference.read_bytes())
    points = source.array('Points').astype(np.float32)
    ref_cells = source.array('Cells','connectivity').astype(np.int64).reshape(-1,8)
    domains = source.array('CellData','Domain_ID')
    fields = {name: source.array('PointData',name) for name in ('Velocity','Pressure','FS_Displacement','Displacement')}
    used = {}
    for name, domain in (('fluid',1), ('solid',2)):
        block = data['domains'][name]
        original_path = args.source/'mesh'/name/'mesh-complete.mesh.vtu'
        converted_path = args.tetra/(name+'.vtu')
        if (sha(original_path) != SOURCE_SHA[name] or sha(converted_path) != TETRA_SHA[name]
                or block['source_mesh_sha256'] != SOURCE_SHA[name] or block['converted_mesh_sha256'] != TETRA_SHA[name]):
            raise ValueError('source or converted mesh hash mismatch')
        original = InlineVtk(original_path.read_bytes())
        original_points = original.array('Points').astype(float)
        original_cells = original.array('Cells','connectivity').astype(np.int64).reshape(-1,8)
        converted, _ = read_output(converted_path)
        indices = np.asarray(block['reference_indices'],dtype=np.int64)
        if (indices.shape != (len(original_points),) or len(np.unique(indices)) != len(indices)
                or np.any(indices < 0) or np.any(indices >= len(points))
                or not np.array_equal(np.asarray(block['points']),original_points)
                or not np.array_equal(converted[:len(original_points)],original_points)
                or not np.array_equal(points[indices],original_points.astype(np.float32))):
            raise ValueError('point mapping mismatch')
        ref_domain_cells = ref_cells[domains == domain]
        allowed = set(np.unique(ref_domain_cells))
        if set(indices) != allowed:
            raise ValueError('wrong reference domain membership')
        expected = sorted(tuple(sorted(map(int,cell))) for cell in indices[original_cells])
        actual = sorted(tuple(sorted(map(int,cell))) for cell in ref_domain_cells)
        if expected != actual:
            raise ValueError('reference connectivity mismatch')
        if set(block['fields']) != set(fields):
            raise ValueError('unexpected field names')
        for field, reference_field in fields.items():
            values = np.asarray(block['fields'][field])
            if not np.array_equal(values,reference_field[indices]):
                raise ValueError('reference field mismatch')
        used[name] = {'indices':set(indices), 'coordinates':{tuple(x) for x in points[indices]},
                      'points':len(indices), 'cells':len(ref_domain_cells)}
    if used['fluid']['indices'] & used['solid']['indices']:
        raise ValueError('reference domains share point indices unexpectedly')
    shared_coordinates = len(used['fluid']['coordinates'] & used['solid']['coordinates'])
    if shared_coordinates != 336:
        raise ValueError('unexpected interface coordinate count')
    audit = {'schema':'heart-svmultiphysics-pipe-reference-node-audit-v1',
        'mapping_sha256':hashlib.sha256(raw).hexdigest(),'reference_sha256':sha(reference),
        'fluid_points':used['fluid']['points'],'solid_points':used['solid']['points'],
        'fluid_cells':used['fluid']['cells'],'solid_cells':used['solid']['cells'],
        'coincident_interface_coordinates':shared_coordinates,'separate_domain_indices':True,
        'fields_verified':sorted(fields),'checks_passed':True,'heart_solution_compared':False,
        'physical_units_verified':False}
    with args.new_audit.open('x') as out:
        json.dump(audit,out,indent=2,sort_keys=True,allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
