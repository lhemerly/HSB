#!/usr/bin/env python3
"""Prepare the prespecified, source-pinned Colebank mouse research pilot."""
import argparse
import csv
import hashlib
import json
import math
import struct
import zlib
from pathlib import Path

SHA256 = '4873911c6df07eb8613b91a9af9f8e0f7c84d6b12a803970f6f460cd46bdf124'
PERIOD = 0.11


def elements(buf):
    pos = 0
    while pos < len(buf):
        if pos + 8 > len(buf):
            raise ValueError('truncated MAT tag')
        tag, size = struct.unpack_from('<II', buf, pos)
        if tag >> 16:
            kind, length = tag & 0xffff, tag >> 16
            if length > 4:
                raise ValueError('invalid short MAT tag')
            data = buf[pos + 4:pos + 4 + length]
            pos += 8
        else:
            kind, length = tag, size
            if pos + 8 + length > len(buf):
                raise ValueError('truncated MAT element')
            data = buf[pos + 8:pos + 8 + length]
            pos += 8 + length + (0 if kind == 15 else (-length) % 8)
        yield kind, data


def read_stacks(path):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != SHA256:
        raise ValueError('source MAT SHA-256 mismatch')
    if raw[126:128] != b'IM':
        raise ValueError('unexpected MAT byte order')
    stacks = {}
    wanted = {'PLV_stack', 'PSA_stack', 'VLV_stack'}
    for kind, data in elements(raw[128:]):
        if kind != 15:
            raise ValueError('expected compressed MAT elements')
        unpacked = list(elements(zlib.decompress(data)))
        if len(unpacked) != 1 or unpacked[0][0] != 14:
            raise ValueError('unexpected MAT matrix')
        parts = list(elements(unpacked[0][1]))
        if len(parts) != 4 or [p[0] for p in parts] != [6, 5, 1, 9]:
            raise ValueError('unexpected MAT matrix layout')
        name = parts[2][1].decode('ascii')
        if name not in wanted:
            continue
        if name in stacks or struct.unpack('<II', parts[1][1]) != (50, 50) or len(parts[3][1]) != 20000:
            raise ValueError('unexpected stack dimensions or duplicate')
        values = struct.unpack('<2500d', parts[3][1])
        if not all(math.isfinite(x) for x in values):
            raise ValueError('non-finite measured value')
        stacks[name] = values
    if set(stacks) != wanted:
        raise ValueError('missing source stack')
    return stacks


def mean_half(stack, first):
    return [sum(stack[col * 50 + row] for col in range(first, first + 25)) / 25 for row in range(50)]


def prepare(source, output):
    stacks = read_stacks(source)
    names = {'plv': 'PLV_stack', 'pao': 'PSA_stack', 'vlv': 'VLV_stack'}
    training = {name: mean_half(stacks[key], 0) for name, key in names.items()}
    holdout = {name: mean_half(stacks[key], 25) for name, key in names.items()}
    v, p, a = training['vlv'], training['plv'], training['pao']
    stroke = max(v) - min(v)
    flow = stroke / PERIOD
    rart = (sum(a) / len(a) - 20) / flow
    emax = max(p) / (min(v) - 5)
    emin = min(p) / max(v)
    cao = stroke / (max(a) - min(a))
    if not all(math.isfinite(x) and x > 0 for x in (stroke, rart, emax, emin, cao)) or emax <= emin:
        raise ValueError('source data yields invalid model parameters')
    case = {
        'simulation_parameters': {'number_of_cardiac_cycles': 30, 'number_of_time_pts_per_cardiac_cycle': 401, 'cardiac_period': PERIOD, 'output_all_cycles': True, 'output_variable_based': True, 'absolute_tolerance': 1e-9},
        'boundary_conditions': [{'bc_name': 'INLET', 'bc_type': 'PRESSURE', 'bc_values': {'P': [5, 5], 't': [0, PERIOD]}}, {'bc_name': 'OUTLET', 'bc_type': 'RESISTANCE', 'bc_values': {'Pd': 20, 'R': rart}}],
        'junctions': [],
        'vessels': [{'vessel_id': 0, 'vessel_name': 'aorta', 'vessel_length': 1, 'boundary_conditions': {'outlet': 'OUTLET'}, 'zero_d_element_type': 'BloodVessel', 'zero_d_element_values': {'C': cao, 'R_poiseuille': 0, 'L': 0}}],
        'valves': [{'type': 'PiecewiseValve', 'name': 'mitral', 'params': {'Rmax': 100, 'Rmin': 0.005, 'upstream_block': 'INLET', 'downstream_block': 'left_ventricle'}}, {'type': 'PiecewiseValve', 'name': 'aortic', 'params': {'Rmax': 100, 'Rmin': 0.001, 'upstream_block': 'left_ventricle', 'downstream_block': 'aorta'}}],
        'chambers': [{'type': 'LinearElastanceChamber', 'name': 'left_ventricle', 'values': {'Emax': emax - emin, 'Epass': emin, 'Vrest': 5}, 'activation_function': {'type': 'piecewise_cosine', 'contract_start': 0, 'contract_duration': 0.4 * PERIOD, 'relax_start': 0.4 * PERIOD, 'relax_duration': 0.3 * PERIOD}}],
        'initial_condition': {'Vc:left_ventricle': 80, 'pressure:aortic:aorta': 20 / cao},
    }
    output.mkdir(mode=0o700, parents=False, exist_ok=False)
    (output / 'case.json').write_text(json.dumps(case, indent=2) + '\n')
    for role, signals in [('training', training), ('holdout', holdout)]:
        for name, values in signals.items():
            with (output / f'{role}-{name}.csv').open('w', newline='') as f:
                writer = csv.writer(f, lineterminator='\n')
                writer.writerow(['time', 'value'])
                writer.writerows((PERIOD * i / 49, value) for i, value in enumerate(values))
    (output / 'preparation.json').write_text(json.dumps({'source_sha256': SHA256, 'training_columns_one_based': [1, 25], 'holdout_columns_one_based': [26, 50], 'period_s': PERIOD, 'closed_valve_resistance': 100, 'parameters': {'Rart': rart, 'Emax': emax, 'Emin': emin, 'Cao': cao}, 'scope': 'one processed mouse recording; not independent patients or clinical validation'}, indent=2) + '\n')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    prepare(args.source, args.output)
