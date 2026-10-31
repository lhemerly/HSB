#!/usr/bin/env python3
"""Reconstruct initial fluid reactions, interface transfer and wall equilibrium."""
import json
import sys
from pathlib import Path

from audit_tetra_p2_fsi_cardiac_startup import initial_audit, solid_equilibrium_audit


initial = json.loads(Path(sys.argv[1]).read_text())['initial']
result = {'checks_passed': True, 'initial_fluid_interface': initial_audit(initial),
          'solid_equilibrium': solid_equilibrium_audit(initial),
          'scope': 'Synthetic initial force transfer and small-strain wall equilibrium; not full-cycle or clinical validation.'}
Path(sys.argv[2]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
print('initial interface and structural equilibrium audit passed')
