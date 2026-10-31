#!/usr/bin/env python3
"""Normalize a source-described CEPS 25.07.04 probe file; no provenance is inferred."""
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

STATES = ('m [adim]', 'h [adim]', 'j [adim]', 'CaI [concentration units]',
          'd [adim]', 'f [adim]', 'x1 [adim]')
POINTS_CM = [(x, y, z) for x in (0., 0.3, 0.6) for y in (0., 0.05, 0.1) for z in (0., 0.05, 0.1)]
COL_HEADER = re.compile(r'^#\s*(\d+)\. (.*)$')
POINT_HEADER = re.compile(r'^Transmembrane voltage \(mV\) at closest point to \(([^,]+),([^,]+),([^,]+)\)$')


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def check_header(columns):
    n = len(POINTS_CM)
    if len(columns) != 1 + n * (1 + len(STATES)) or columns[0] != 'Time':
        raise ValueError('unexpected CEPS columns')
    for i, point in enumerate(POINTS_CM):
        match = POINT_HEADER.fullmatch(columns[1 + i])
        if match is None:
            raise ValueError('unexpected CEPS voltage header')
        coordinates = [float(value) for value in match.groups()]
        if any(not math.isfinite(a) or abs(a - b) > 1e-12 for a, b in zip(coordinates, point, strict=True)):
            raise ValueError('CEPS probe header coordinate mismatch')
    for i in range(n):
        for j, state in enumerate(STATES):
            if columns[1 + n + i * len(STATES) + j] != f'ionic state var "{state}" at closest point to probe #{i}':
                raise ValueError('unexpected CEPS ionic header')


def read_probes(path, steps, dt_ms, sample_every):
    columns, samples, final_row = [], [], None
    row_count = 0
    data_started = False
    expected_columns = 1 + len(POINTS_CM) * (1 + len(STATES))
    with path.open() as stream:
        for raw in stream:
            if len(raw) > 65536:
                raise ValueError('CEPS line size limit')
            line = raw.strip()
            if not line:
                continue
            if line.startswith('#'):
                if data_started:
                    raise ValueError('comment after CEPS data')
                match = COL_HEADER.match(line)
                if match:
                    if int(match.group(1)) != len(columns) + 1:
                        raise ValueError('CEPS column numbering mismatch')
                    columns.append(match.group(2))
                continue
            if not data_started:
                check_header(columns)
                data_started = True
            try:
                data = [float(field) for field in line.split()]
            except ValueError as error:
                raise ValueError('invalid CEPS numeric data') from error
            if len(data) != expected_columns or any(not math.isfinite(value) for value in data):
                raise ValueError('invalid CEPS numeric row')
            if row_count <= steps:
                if abs(data[0] - row_count * dt_ms) > 1e-8:
                    raise ValueError('CEPS time grid mismatch')
                if row_count % sample_every == 0:
                    samples.append(data[1:1 + len(POINTS_CM)])
                if row_count == steps:
                    final_row = data
            elif row_count != steps + 1 or data != final_row:
                raise ValueError('unexpected duplicate or extra CEPS data')
            row_count += 1
    if not data_started or row_count not in (steps + 1, steps + 2):
        raise ValueError('incomplete CEPS probe data')
    if len(samples) != steps // sample_every + 1:
        raise ValueError('missing CEPS samples')
    return samples, row_count == steps + 2


def normalize(source, case, probes, output):
    manifest = json.loads((case / 'case-manifest.json').read_text())
    factor = manifest.get('time_factor')
    if (manifest.get('schema') != 'heart-ceps-br77-case-v1' or manifest.get('ceps_expected_version') != '25.07.04'
            or factor not in (1, 2) or manifest.get('refinement') not in (2, 4)
            or manifest.get('time_step_ms') != .0005 / factor or manifest.get('end_time_ms') != 20.
            or manifest.get('sample_period_ms') != .1 or manifest.get('probe_points_cm') != [list(p) for p in POINTS_CM]):
        raise ValueError('invalid candidate case manifest')
    for path, key in [(source / 'slab.vtu', 'source_vtu_sha256'), (case / 'case.yaml', 'case_yaml_sha256'),
                      (case / 'slab-point-stimulus.vtk', 'candidate_vtk_sha256')]:
        if sha(path) != manifest[key]:
            raise ValueError('candidate case input hash mismatch')
    piece = ET.parse(source / 'slab.vtu').find('./UnstructuredGrid/Piece')
    xyz = [float(x) for x in piece.find('./Points/DataArray').text.split()]
    vertices = list(zip(xyz[::3], xyz[1::3], xyz[2::3], strict=True))
    for point in POINTS_CM:
        matches = sum(all(abs(100 * v - p) < 1e-12 for v, p in zip(vertex, point, strict=True)) for vertex in vertices)
        if matches != 1:
            raise ValueError('probe does not match a unique mesh vertex')
    if probes.stat().st_size > 1024 * 1024 * 1024:
        raise ValueError('CEPS probe file size limit')
    samples, duplicate_final = read_probes(probes, 40_000 * factor, .0005 / factor, 200 * factor)
    if len(samples) != 201:
        raise ValueError('incorrect sample count')
    with output.open('x', newline='') as stream:
        writer = csv.writer(stream, lineterminator='\n')
        writer.writerow(['probe_id', 'x_m', 'y_m', 'z_m', 'time_ms', 'voltage_mv'])
        for sample, voltages in enumerate(samples):
            for probe, (xyz_cm, voltage) in enumerate(zip(POINTS_CM, voltages, strict=True)):
                writer.writerow([probe, *(v / 100 for v in xyz_cm), sample / 10, voltage])
    return {'status': 'normalized', 'samples': len(samples) * len(POINTS_CM),
            'duplicate_final_row_removed': duplicate_final, 'ceps_execution_verified': False,
            'physical_setup_verified': False, 'clinical_validation': False,
            'input_sha256': sha(probes), 'output_sha256': sha(output)}


if __name__ == '__main__':
    if len(sys.argv) != 5:
        raise SystemExit('usage: normalize_ceps_br77_traces.py EXPORTED_SLAB CASE_DIR CEPS_PROBES NEW_OUTPUT.csv')
    print(json.dumps(normalize(*(Path(p) for p in sys.argv[1:])), sort_keys=True))
