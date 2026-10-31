#!/usr/bin/env python3
"""Reject corrupted fields and ALE data in the independent backflow audit."""
import copy
import json
from pathlib import Path
import sys

from audit_tetra_p2_backflow import audit


original = json.loads(Path(sys.argv[1]).read_text())
if not audit(original)['checks_passed']:
    raise RuntimeError('original fixture failed')
for mutation in ('momentum', 'velocity', 'pressure', 'missing_face', 'wrong_coefficient', 'moving_mesh',
                 'midpoint_velocity', 'midpoint_reaction', 'nonfinite_pressure', 'nonfinite_energy', 'duplicate_face'):
    data = copy.deepcopy(original)
    if mutation == 'momentum':
        data['runs'][0]['momentum_residual_n'][0][0] += 0.1
    elif mutation == 'velocity':
        data['runs'][0]['velocity'][0][0] += 0.1
    elif mutation == 'pressure':
        data['runs'][0]['pressure'][0] += 0.1
    elif mutation == 'missing_face':
        data['backflow_faces'].pop()
    elif mutation == 'wrong_coefficient':
        data['backflow_coefficient'] = 0.3
    elif mutation == 'moving_mesh':
        data['moving']['mesh_velocity'] = [[0., 0., 0.] for _ in data['moving']['mesh_velocity']]
    elif mutation == 'midpoint_velocity':
        data['midpoint']['runs'][0]['velocity'][0][0] += 0.1
    elif mutation == 'midpoint_reaction':
        data['midpoint']['runs'][0]['momentum_residual_n'][0][0] += 0.1
    elif mutation == 'nonfinite_pressure':
        data['runs'][0]['pressure'][0] = float('nan')
    elif mutation == 'nonfinite_energy':
        data['runs'][0]['energy_residual_j'] = float('nan')
    else:
        data['backflow_faces'].append(data['backflow_faces'][0])
    try:
        audit(data)
    except ValueError:
        print(mutation + ' mutation rejected')
    else:
        raise RuntimeError(mutation + ' mutation accepted')
