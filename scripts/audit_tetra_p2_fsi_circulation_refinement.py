#!/usr/bin/env python3
"""Inspect synthetic coupled-startup output; differences are not exact errors."""
import json
import math
import sys
from pathlib import Path


def flatten(value):
    if isinstance(value, list):
        for item in value:
            yield from flatten(item)
    else:
        yield float(value)


def maximum_difference(a, b):
    left, right = list(flatten(a)), list(flatten(b))
    if len(left) != len(right) or not left:
        raise ValueError('incompatible comparison arrays')
    differences = [abs(x - y) for x, y in zip(left, right)]
    if not all(math.isfinite(x) for x in differences):
        raise ValueError('nonfinite comparison')
    return max(differences)


def main():
    source, destination = map(Path, sys.argv[1:3])
    data = json.loads(source.read_text())
    if data['schema'] != 'tetra-p2-fsi-circulation-refinement-v1':
        raise ValueError('unexpected schema')
    fields = ['solid_displacement_m', 'solid_velocity_m_s', 'fluid_velocity_m_s',
              'fluid_pressure_pa', 'circulation_pressure_pa']
    report = {'scope': 'synthetic startup; successive differences are not exact errors', 'profiles': {}}
    for profile in ['Constant', 'Linear']:
        cases = [c for c in data['cases'] if c['profile'] == profile]
        if [c['steps'] for c in cases] != [1, 2, 4, 8, 16]:
            raise ValueError('missing resolution')
        differences = {}
        for field in fields:
            values = [maximum_difference(a['result'][field], b['result'][field])
                      for a, b in zip(cases, cases[1:])]
            differences[field] = {'successive_maximum_absolute': values,
                                  'strictly_decreasing': all(a > b for a, b in zip(values, values[1:]))}
        max_pressure = max_volume = max_source = max_integral = 0.0
        nonconstant = False
        for case in cases:
            rows = case['result']['steps']
            if len(rows) != case['steps'] or abs(case['result']['time_s'] - data['duration_s']) > 1e-14:
                raise ValueError('time or step count mismatch')
            for row in rows:
                max_pressure = max(max_pressure, abs(row['pressure_residual_pa']))
                max_volume = max(max_volume, abs(row['volume_change_m3']))
                max_source = max(max_source, abs(row['source_residual_m3']))
                for start, end, vol in zip(row['source_start_m3_s'], row['source_end_m3_s'], row['relative_volume_m3']):
                    max_integral = max(max_integral, abs(0.5 * (start + end) * case['dt_s'] - vol))
                    nonconstant |= abs(end - start) > 1e-14
        if max_pressure > 1e-5 or max_volume > 1e-18 or max_source > 1e-18 or max_integral > 1e-25:
            raise ValueError('pressure or volume ledger exceeds test threshold')
        if (profile == 'Linear') != nonconstant:
            raise ValueError('source profile not exercised')
        report['profiles'][profile] = {'successive_differences': differences,
            'maximum_pressure_residual_pa': max_pressure, 'maximum_total_volume_change_m3': max_volume,
            'maximum_circuit_source_residual_m3': max_source, 'maximum_source_integral_error_m3': max_integral,
            'nonconstant_source_observed': nonconstant}
    report['ledger_checks_passed'] = True
    destination.write_text(json.dumps(report, indent=2) + '\n')


if __name__ == '__main__':
    main()
