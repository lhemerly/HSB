#!/usr/bin/env python3
"""Confirm rejection of broken nonlinear-sequence links and force ledgers."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile


original = json.loads(Path(sys.argv[1]).read_text())
auditor = Path(__file__).with_name('audit_hyperelastic_matching_fsi.py')
for kind in ('old_fluid_velocity_m_s', 'old_fluid_pressure_pa', 'old_fluid_momentum_residual_n',
             'old_solid_displacement_m', 'old_solid_velocity_m_s', 'old_solid_acceleration_m_s2',
             'old_solid_force_n', 'fluid_solves', 'force_n'):
    data = copy.deepcopy(original)
    step = data['runs'][0]['steps'][1]
    if kind == 'fluid_solves':
        step[kind] = 1
    elif kind == 'old_fluid_pressure_pa':
        step[kind][0] += 0.01
    else:
        step[kind][0][0] += 0.01
    with tempfile.TemporaryDirectory(prefix='heart-nonlinear-fsi-mutation-') as directory:
        path = Path(directory) / 'trace.json'
        path.write_text(json.dumps(data))
        result = subprocess.run([sys.executable, str(auditor), str(path), str(Path(directory) / 'audit.json')],
                                capture_output=True, text=True, check=False)
        if result.returncode == 0:
            raise RuntimeError(kind + ' mutation accepted')
        print(kind + ' mutation rejected')
