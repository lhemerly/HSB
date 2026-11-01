"""Exercise CLI preflight rejection using an existing synthetic v3 case.

Usage: python3 scripts/check_prepared_centerline_guards.py BINARY PREP SEG LINE DATA CONFIG
Uses a solver that writes a marker if launched; this is not a solver benchmark.
"""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
if len(sys.argv) != 7 or not __debug__:
    raise SystemExit(__doc__)
binary, prep, seg, line, data, config = [Path(v).resolve() for v in sys.argv[1:]]
with tempfile.TemporaryDirectory(prefix='heart-centerline-guards-') as tmp:
    root = Path(tmp)
    copied = root/'prep'
    shutil.copytree(prep,copied)
    marker = root/'solver-started'
    solver = root/'solver'
    solver.write_text('#!/bin/sh\nprintf started > "'+str(marker)+'"\nexit 0\n')
    solver.chmod(0o700)
    def invoke(name, current_prep, centerline, direct=False):
        dest = root/name
        args = [binary,'fit-0d','--solver',solver]
        if direct:
            args += ['--case',current_prep/'case.json']
        else:
            args += ['--prepared',current_prep,'--segmentation',seg]
        if centerline is not None:
            args += ['--centerline',centerline]
        args += ['--data',data,'--config',config,'--output',dest]
        result = subprocess.run(args,capture_output=True,text=True)
        assert result.returncode != 0 and not dest.exists() and not marker.exists(), (name,result.stdout,result.stderr)
    invoke('missing',copied,None)
    altered = root/'altered.vtp'
    altered.write_bytes(line.read_bytes()+b' ')
    invoke('altered',copied,altered)
    receipt = copied/'geometry.json'
    info = json.loads(receipt.read_bytes())
    info['centerline_source']['selected_points_m'][0][0] += 0.001
    receipt.write_text(json.dumps(info))
    invoke('wrong-selection',copied,line)
    invoke('direct-with-line',copied,line,direct=True)
    print('missing, altered, mismatched selected path, and direct-case centerlines rejected before solver launch')
