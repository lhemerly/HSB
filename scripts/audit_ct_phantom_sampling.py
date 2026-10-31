#!/usr/bin/env python3
"""Independent rational-grid audit of the synthetic CT sampling test's log."""
import hashlib
import json
import math
import re
import sys
from fractions import Fraction
from pathlib import Path

if len(sys.argv) != 2:
    raise SystemExit('usage: python3 scripts/audit_ct_phantom_sampling.py TEST_LOG')
raw = Path(sys.argv[1]).read_bytes()
lines = raw.decode('utf-8').splitlines()
pattern = re.compile(r'^h_mm=(0\.500|0\.125) offset=\((-?0\.25|0\.00),(-?0\.25|0\.00)\) count=(\d+) area_m2=([^ ]+) delta_rounded_m2=([^ ]+) delta_unrounded_m2=([^ ]+)$')
seen = {}
rounded = math.pi * 0.003 * 0.0015 * 0.755
unrounded = math.pi * 0.003 * 0.0015 * 0.75
for line in lines:
    match = pattern.fullmatch(line)
    if not match:
        continue
    spacing, x_offset, y_offset, native_count, native_area, _, _ = match.groups()
    intervals = {'0.500': 20, '0.125': 80}[spacing]
    h_mm = Fraction(10, intervals)
    ox, oy = Fraction(x_offset), Fraction(y_offset)
    key = (spacing, x_offset, y_offset)
    if key in seen:
        raise ValueError('duplicate sampling case')
    count = 0
    for y in range(intervals + 1):
        yy = (Fraction(y - intervals // 2) - oy) * h_mm
        for x in range(intervals + 1):
            xx = (Fraction(x - intervals // 2) - ox) * h_mm
            if (xx / 3) ** 2 + (yy / Fraction(3, 2)) ** 2 <= Fraction(151, 200):
                count += 1
    if count != int(native_count):
        raise AssertionError(f'count mismatch: {key}')
    area = float(native_area)
    pixel_area = float(h_mm / 1000) ** 2
    if not math.isfinite(area) or abs(area - count * pixel_area) > pixel_area + 1e-18:
        raise AssertionError(f'area versus pixel count: {key}')
    seen[key] = {'spacing_mm': float(spacing), 'offset_in_pixels': [float(ox), float(oy)], 'selected_pixels': count, 'area_m2': area, 'error_rounded_reference_m2': area - rounded, 'error_unrounded_reference_m2': area - unrounded}
if len(seen) != 18 or set(seen) != {(h, x, y) for h in ('0.500', '0.125') for x in ('-0.25', '0.00', '0.25') for y in ('-0.25', '0.00', '0.25')}:
    raise ValueError('missing or unexpected sampling case')
rows = list(seen.values())
rms = {h: math.sqrt(sum(row['error_rounded_reference_m2'] ** 2 for row in rows if row['spacing_mm'] == float(h)) / 9) for h in ('0.500', '0.125')}
if not rms['0.125'] < rms['0.500']:
    raise AssertionError('preregistered aggregate RMS gate failed')
if not (abs(seen['0.500', '0.00', '0.00']['error_unrounded_reference_m2']) < abs(seen['0.125', '0.00', '0.00']['error_unrounded_reference_m2'])):
    raise AssertionError('original gate did not reproduce its reported failure')
print(json.dumps({'input_log_sha256': hashlib.sha256(raw).hexdigest(), 'count_method': 'exact rational inequality over 2D sample centers', 'rounded_reference_m2': rounded, 'unrounded_reference_m2': unrounded, 'rms_rounded_m2': rms, 'original_zero_offset_gate': 'failed as before', 'cases': rows}, indent=2, sort_keys=True))
