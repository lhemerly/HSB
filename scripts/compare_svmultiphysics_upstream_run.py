#!/usr/bin/env python3
"""Compare a new svMultiPhysics pipe result with its pinned upstream reference."""
import argparse
import hashlib
import json
from pathlib import Path
import sys

import numpy as np

from vtk_inline_reference import InlineVtk

REFERENCE_SHA256 = 'b13d09a343a3fd8d033b0e3ecaf2cd94ce68e2ee8665144f7a53cca201db4266'
# Pinned upstream tests/conftest.py field tolerances, including absolute rtol.
LIMITS = {'Displacement': 1e-10, 'Pressure': 1e-6, 'Velocity': 1e-7}
EXPECTED_TIME = 5e-4
TIME_ABSOLUTE_TOLERANCE = 1e-10


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def field_metrics(actual, reference, tolerance):
    if actual.shape != reference.shape or not np.isfinite(actual).all() or not np.isfinite(reference).all():
        raise ValueError('field shape or finiteness differs')
    absolute = np.abs(actual - reference)
    allowed = tolerance + tolerance * np.abs(reference)
    return {'max_absolute_error': float(np.max(absolute)),
            'rms_absolute_error': float(np.sqrt(np.mean(absolute * absolute))),
            'failed_components': int(np.count_nonzero(absolute > allowed)),
            'components': int(absolute.size),
            'absolute_and_relative_tolerance': tolerance}


def time_metadata(vtk):
    nodes = [n for n in vtk.root.iter('DataArray') if n.get('Name') == 'TimeValue']
    if not nodes:
        return {'status': 'absent', 'passed': False, 'expected': EXPECTED_TIME,
                'absolute_tolerance': TIME_ABSOLUTE_TOLERANCE}
    valid_nodes = (vtk.root.findall('./UnstructuredGrid/FieldData/DataArray') +
                   vtk.piece.findall('FieldData/DataArray'))
    if len(nodes) != 1 or nodes[0] not in valid_nodes:
        raise ValueError('ambiguous or misplaced TimeValue')
    node = nodes[0]
    if (node.get('type') not in ('Float32', 'Float64') or node.get('NumberOfComponents', '1') != '1'
            or node.get('NumberOfTuples', '1') != '1'):
        raise ValueError('invalid TimeValue type or components')
    value = vtk.array_node(node)
    if value.shape != (1,) or not np.isfinite(value).all():
        raise ValueError('invalid TimeValue value')
    observed = float(value[0]); error = abs(observed-EXPECTED_TIME)
    return {'status': 'verified' if error <= TIME_ABSOLUTE_TOLERANCE else 'mismatch',
            'passed': error <= TIME_ABSOLUTE_TOLERANCE, 'observed': observed,
            'expected': EXPECTED_TIME, 'absolute_error': error,
            'absolute_tolerance': TIME_ABSOLUTE_TOLERANCE}


def compare(reference_raw, actual_raw):
    if sha(reference_raw) != REFERENCE_SHA256:
        raise ValueError('reference hash differs from pinned upstream file')
    reference, actual = InlineVtk(reference_raw), InlineVtk(actual_raw)
    for section, name in (('Points', None), ('Cells', 'connectivity'), ('Cells', 'offsets'),
                          ('Cells', 'types'), ('CellData', 'Domain_ID'), ('CellData', 'Mesh_ID')):
        if not np.array_equal(actual.array(section, name), reference.array(section, name)):
            raise ValueError(f'geometry, ordering or domain differs: {section}/{name}')
    fields = {name: field_metrics(actual.array('PointData', name), reference.array('PointData', name), limit)
              for name, limit in LIMITS.items()}
    timing = time_metadata(actual)
    fields_passed = all(f['failed_components'] == 0 for f in fields.values())
    return {'schema': 'heart-svmultiphysics-upstream-reproduction-v2',
            'source_reference_sha256': sha(reference_raw), 'solver_output_sha256': sha(actual_raw),
            'scope': 'One upstream 3D FSI regression; no Heart comparison or clinical validation',
            'matching_geometry_connectivity_and_domains': True,
            'time_metadata': timing,
            'fields': fields,
            'field_tolerances_passed': fields_passed,
            'reproduction_passed': fields_passed and timing['passed'],
            'limitations': ['The container release is not proven to be built from the reference input commit',
                            'No Heart/upstream field comparison, convergence or clinical validation']}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('reference', type=Path)
    parser.add_argument('output', type=Path)
    parser.add_argument('new_report', type=Path)
    args = parser.parse_args()
    result = compare(args.reference.read_bytes(), args.output.read_bytes())
    with args.new_report.open('x') as stream:
        json.dump(result, stream, indent=2, sort_keys=True, allow_nan=False)
        stream.write('\n')
    if not result['reproduction_passed']:
        sys.exit(1)


if __name__ == '__main__':
    main()
