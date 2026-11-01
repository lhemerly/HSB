#!/usr/bin/env python3
"""Prepare a hash-identified published processed-MRI research case; not a general MAT reader."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import struct
import zlib

SHA256 = 'f95a207bc2369a28319068fc825f134fce85b837688ce0acf452cc2d45462291'
SOURCE = 'https://github.com/kajtu/cardiovascularavatar_T2D_HT/blob/395ebf587849d7ee92d94a13ecfb1eaedea5622b/Data/inputdata_avatarmodel_P1.mat'


def elements(data):
    pos = 0
    while pos < len(data):
        if len(data) - pos < 8:
            raise ValueError('truncated MAT element')
        tag, size = struct.unpack_from('<II', data, pos)
        if tag >> 16:
            kind, count = tag & 0xffff, tag >> 16
            if count > 4:
                raise ValueError('invalid small MAT element')
            body = data[pos + 4:pos + 4 + count]
            pos += 8
        else:
            kind, count = tag, size
            if count > len(data) - pos - 8:
                raise ValueError('truncated MAT payload')
            body = data[pos + 8:pos + 8 + count]
            pos += 8 + count + (0 if kind == 15 else (-count) % 8)
        yield kind, body


def read_structs(raw):
    if len(raw) > 100000 or raw[126:128] != b'IM':
        raise ValueError('unexpected MAT format')
    result = {}
    for kind, compressed in elements(raw[128:]):
        if kind != 15:
            raise ValueError('expected compressed matrix')
        dec = zlib.decompressobj()
        block = dec.decompress(compressed, 1000000)
        if not dec.eof or dec.unused_data or dec.unconsumed_tail:
            raise ValueError('invalid or oversized compressed data')
        matrices = list(elements(block))
        if len(matrices) != 1 or matrices[0][0] != 14:
            raise ValueError('expected one matrix')
        parts = list(elements(matrices[0][1]))
        if len(parts) < 5 or (struct.unpack_from('<I', parts[0][1])[0] & 0xff) != 2:
            raise ValueError('expected scalar struct')
        if struct.unpack('<ii', parts[1][1]) != (1, 1):
            raise ValueError('expected scalar struct dimensions')
        name = parts[2][1].decode('ascii')
        width = struct.unpack('<I', parts[3][1])[0]
        names_raw = parts[4][1]
        if not width or len(names_raw) % width:
            raise ValueError('invalid field names')
        names = [names_raw[i:i + width].split(b'\0')[0].decode('ascii') for i in range(0, len(names_raw), width)]
        if len(names) != len(parts) - 5 or len(set(names)) != len(names):
            raise ValueError('invalid struct fields')
        fields = {}
        required = {'data': {'AV', 'AC', 'time', 'SBP', 'DBP'}, 'paramdata': {'T', 'AV_Flow', 'Caa'}}
        for field_name, (matrix_kind, matrix) in zip(names, parts[5:]):
            if field_name not in required.get(name, set()):
                continue
            if matrix_kind != 14:
                raise ValueError('expected field matrix')
            child = list(elements(matrix))
            if len(child) != 4:
                raise ValueError('unexpected field structure')
            dims = struct.unpack('<ii', child[1][1])
            numeric_kind, payload = child[3]
            fmt = {9: 'd', 2: 'B'}.get(numeric_kind)
            if not fmt or min(dims) < 1 or math.prod(dims) * struct.calcsize(fmt) != len(payload):
                raise ValueError('unexpected numeric field')
            values = struct.unpack('<' + str(math.prod(dims)) + fmt, payload)
            if not all(math.isfinite(x) for x in values):
                raise ValueError('nonfinite field')
            fields[field_name] = (dims, values)
        result[name] = fields
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('output', type=Path, help='new private output directory')
    parser.add_argument('--source-sha256', help='expected SHA-256; default is the original P1 file')
    parser.add_argument('--source-url', help='caller-asserted source URL, recorded in the receipt')
    policy = parser.add_mutually_exclusive_group()
    policy.add_argument('--acknowledge-discontinuous-inlet', action='store_true', help='research only: allow this waveform\'s measured endpoint gap without changing the samples')
    policy.add_argument('--close-inlet-endpoints', action='store_true', help='research sensitivity only: set the first and last inlet values to their mean')
    args = parser.parse_args()
    if (args.source_sha256 is None) != (args.source_url is None):
        raise ValueError('source SHA-256 and URL must be supplied together')
    if args.source_sha256 is None:
        args.source_sha256, args.source_url = SHA256, SOURCE
    if len(args.source_sha256) != 64 or any(c not in '0123456789abcdef' for c in args.source_sha256):
        raise ValueError('expected lowercase hexadecimal SHA-256')
    raw = args.source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != args.source_sha256:
        raise ValueError('source SHA-256 differs from expected file')
    structs = read_structs(raw)
    data, params = structs['data'], structs['paramdata']
    def scalar(fields, name):
        dims, values = fields[name]
        if dims != (1, 1):
            raise ValueError('expected scalar ' + name)
        return values[0]
    def waveform(name):
        dims, values = data[name]
        if dims != (40, 3):
            raise ValueError('expected 40 by 3 waveform')
        times, flow = values[:40], values[40:80]
        if any(b <= a for a, b in zip(times, times[1:])):
            raise ValueError('waveform time is not strictly increasing')
        return times, flow
    t, inlet = waveform('AV')
    t_out, outlet = waveform('AC')
    period = scalar(params, 'T')
    if t != t_out or abs(t[0]) > 1e-12 or abs(t[-1] - period) > 1e-10:
        raise ValueError('waveform time does not span the declared cycle')
    if data['time'][0] != (1, 40) or params['AV_Flow'][0] != (1, 40) or data['time'][1] != t or params['AV_Flow'][1] != inlet:
        raise ValueError('source waveform consistency check failed')
    sbp, dbp = scalar(data, 'SBP'), scalar(data, 'DBP')
    caa = scalar(params, 'Caa')
    mean = sum(inlet) / len(inlet)
    pp = sbp - dbp
    gap = abs(inlet[-1] - inlet[0])
    if min(period, caa, mean, pp) <= 0 or not math.isfinite(gap):
        raise ValueError('source violates pilot assumptions')
    imposed = list(inlet)
    if args.close_inlet_endpoints:
        imposed[0] = imposed[-1] = 0.5 * inlet[0] + 0.5 * inlet[-1]
    imposed_gap = abs(imposed[-1] - imposed[0])
    endpoint_tolerance = gap if args.acknowledge_discontinuous_inlet else (0.0 if args.close_inlet_endpoints else 15.0)
    if imposed_gap > endpoint_tolerance:
        raise ValueError('inlet endpoint gap exceeds the pilot limit')
    def integrated_volume(values):
        return sum((t[i + 1] - t[i]) * (values[i] + values[i + 1]) / 2 for i in range(39))
    rtot = (dbp + (1 / 3 + (60 / period) * .0012) * pp) / mean
    ctot = mean / pp
    case = {'boundary_conditions': [
        {'bc_name': 'INFLOW', 'bc_type': 'FLOW', 'bc_values': {'Q': [0.0, 0.0], 't': [0.0, period]}},
        {'bc_name': 'OUT', 'bc_type': 'RCR', 'bc_values': {'C': ctot, 'Pd': 0.0, 'Rd': .9 * rtot, 'Rp': .1 * rtot}}],
        'simulation_parameters': {'number_of_cardiac_cycles': 10, 'number_of_time_pts_per_cardiac_cycle': 801, 'output_all_cycles': True, 'absolute_tolerance': 1e-9, 'output_variable_based': True},
        'vessels': [{'boundary_conditions': {'inlet': 'INFLOW', 'outlet': 'OUT'}, 'vessel_id': 0, 'vessel_length': 1.0, 'vessel_name': 'branch0_seg0', 'zero_d_element_type': 'BloodVessel', 'zero_d_element_values': {'R_poiseuille': .01, 'C': caa}}]}
    config = {'schema': 'heart-0d-inlet-setup-v2', 'boundary_name': 'INFLOW', 'periodicity': 'repeat', 'time_case_units_per_data_unit': 1.0, 'time_offset_case_units': 0.0, 'flow_case_units_per_data_unit': 1.0, 'flow_offset_case_units': 0.0, 'endpoint_tolerance_case_units': endpoint_tolerance, 'data_time_unit': 's', 'data_flow_unit': 'mL/s', 'case_time_unit': 's', 'case_flow_unit': 'mL/s', 'provenance': 'Published processed 4D-flow MRI valve waveform; retrospective endpoints differ; research only', 'solver_rho_infty': 0.0}
    endpoint_policy = 'symmetric endpoint mean, interior samples unchanged' if args.close_inlet_endpoints else ('acknowledged measured gap, samples unchanged' if args.acknowledge_discontinuous_inlet else 'fixed pilot limit')
    receipt = {'source': args.source_url, 'source_sha256': args.source_sha256, 'samples': 40, 'period_s': period, 'comparison_time_offset_s': -9 * period, 'endpoint_difference_ml_per_s': inlet[-1] - inlet[0], 'imposed_endpoint_gap_ml_per_s': imposed_gap, 'first_endpoint_adjustment_ml_per_s': imposed[0] - inlet[0], 'last_endpoint_adjustment_ml_per_s': imposed[-1] - inlet[-1], 'integrated_inlet_volume_change_ml': integrated_volume(imposed) - integrated_volume(inlet), 'imposed_waveform': 'valve-closed.csv' if args.close_inlet_endpoints else 'valve.csv', 'endpoint_tolerance_ml_per_s': endpoint_tolerance, 'endpoint_policy': endpoint_policy, 'note': 'Source URL is caller-asserted; same acquisition for inlet and comparison. Assumptions are not clinically validated.'}
    os.mkdir(args.output, 0o700)
    os.chmod(args.output, 0o700)
    def write(name, contents):
        fd = os.open(args.output / name, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        with os.fdopen(fd, 'w', newline='') as stream:
            contents(stream)
    curves = [('valve.csv', inlet), ('ascending-aorta.csv', outlet)]
    if args.close_inlet_endpoints:
        curves.append(('valve-closed.csv', imposed))
    for name, flow in curves:
        def emit_csv(stream, flow=flow):
            writer = csv.writer(stream)
            writer.writerow(['time', 'value'])
            writer.writerows(zip(t, flow))
        write(name, emit_csv)
    for name, obj in [('case.json', case), ('inlet-config.json', config), ('preparation.json', receipt)]:
        write(name, lambda stream, obj=obj: json.dump(obj, stream, indent=2, allow_nan=False))
    print('Prepared private research inputs in', args.output)


if __name__ == '__main__':
    main()
