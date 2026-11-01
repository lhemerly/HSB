#!/usr/bin/env python3
"""Generate synthetic off-grid inlet observations from the pinned example waveform."""
import sys
from pathlib import Path
import audit_svoned_bifurcation_native as native

if len(sys.argv) != 3:
    raise SystemExit('usage: make_svoned_inlet_observations.py INPUT NEW_CSV')
source, output = map(Path, sys.argv[1:])
if native.sha(source) != native.INPUT_HASH:
    raise ValueError('expected the pinned upstream bifurcation input')
pulse = native.table(source)
with output.open('x') as f:
    f.write('time,value,stddev\n')
    for i in range(1, 100):
        t = (i + 0.5) * .01087
        f.write(f'{t:.17g},{native.wave(pulse,t):.17g},1\n')
