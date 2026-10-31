#!/usr/bin/env python3
"""Generate predetermined synthetic small-step isolation inputs once."""
import hashlib
import json
import sys
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit('usage: make_svoned_small_step_controls.py REPO NEW_OUTPUT_DIR')
repo, out = map(Path, sys.argv[1:])
out.mkdir(parents=False, exist_ok=False)
items = []
for steps in (3200, 6400):
    base = (repo / f'examples/svoned-pulse-tube-200-{steps}.in').read_text()
    assert 'SEGMENT seg0 0 10.0 200 0 1' in base
    assert '0.05 0.5' in base and 'RCR OUTLETDATA' in base
    assert '0.0 50.0\n0.0 0.001\n0.0 50.0\n' in base
    variants = {
        'mesh50': (base.replace('10.0 200 0 1', '10.0 50 0 1'),50,'pulse'),
        'mesh100': (base.replace('10.0 200 0 1', '10.0 100 0 1'),100,'pulse'),
        'resistance': (base.replace('RCR OUTLETDATA', 'RESISTANCE OUTLETDATA').replace('0.0 50.0\n0.0 0.001\n0.0 50.0\n', '0.0 100.0\n'),200,'pulse'),
        'zero_inlet': (base.replace('0.05 0.5','0.05 0.0'),200,'zero'),
        'no_stabilization': (base.replace('FLOW 1.0e-8 1 1','FLOW 1.0e-8 1 0'),200,'pulse'),
    }
    for name,(text,cells,waveform) in variants.items():
        if text == base:
            raise ValueError(f'control {name} did not alter the input')
        target=out/f'{name}-{steps}.in'
        target.write_text(text)
        items.append({'name':name,'steps':steps,'cells':cells,'waveform':waveform,'input':target.name,'input_sha256':hashlib.sha256(target.read_bytes()).hexdigest()})
(out/'manifest.json').write_text(json.dumps(items,indent=2,sort_keys=True)+'\n')
