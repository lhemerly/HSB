#!/usr/bin/env python3
"""Reconstruct interface work and kinematic history from a detailed cycle trace."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: audit_objective_interface_work.py TRACE_JSON AUDIT_JSON')
    raw = Path(sys.argv[1]).read_bytes(); data = json.loads(raw); rows = data['observations']
    assert len(rows) == data['steps']
    nodes = np.unique(np.asarray(data['interface_face_nodes'], dtype=int))
    vertices = np.asarray(data['interface_nodes'], dtype=int)
    old_u = np.asarray(data['initial_solid_displacement']); old_f = np.asarray(data['initial_solid_force'])
    old_x = np.asarray(data['initial_fluid_vertices']); old_wall = np.asarray(data['initial_fluid_velocity'])[vertices]
    max_solid_error = max_fluid_error = max_temporal_error = 0.
    max_history_error = max_wall_mesh_error = max_mismatch = max_wall_gate = 0.
    max_solid_work = max_fluid_work = max_temporal_work = max_power = 0.
    total_solid_work = total_fluid_work = 0.; corrected = 0
    for row in rows:
        diag = row['fsi_diagnostics']; obj = row['objective_step_diagnostics']; dt = row['dt_s']
        u = np.asarray(row['solid_displacement']); force = np.asarray(row['solid_force'])
        fluid_force = -np.asarray(row['stage_momentum_residual'])[nodes]
        fluid_velocity = np.asarray(row['stage_velocity'])[nodes]
        solid_work = float(np.sum(0.5 * (old_f + force) * (u - old_u)))
        fluid_work = float(dt * np.sum(fluid_force * fluid_velocity))
        max_solid_error = max(max_solid_error, abs(solid_work - diag['structural_interface_work_j']))
        max_fluid_error = max(max_fluid_error, abs(fluid_work - diag['fluid_interface_work_j']))
        max_temporal_error = max(max_temporal_error, abs(fluid_work - solid_work - diag['temporal_interface_work_mismatch_j']))
        max_solid_work = max(max_solid_work, abs(solid_work)); max_fluid_work = max(max_fluid_work, abs(fluid_work))
        max_temporal_work = max(max_temporal_work, abs(fluid_work - solid_work)); max_power = max(max_power, abs(diag['interface_power_residual_w']))
        total_solid_work += solid_work; total_fluid_work += fluid_work
        x = np.asarray(row['fluid_vertices']); wall = np.asarray(row['interface_wall_velocity'])
        history = 2 * (x[vertices] - old_x[vertices]) / dt - old_wall
        max_history_error = max(max_history_error, float(np.max(np.abs(wall - history))))
        max_wall_mesh_error = max(max_wall_mesh_error, float(np.max(np.abs(wall - np.asarray(row['endpoint_mesh_velocity'])[vertices]))))
        max_mismatch = max(max_mismatch, obj['mismatch_after_m_s']); max_wall_gate = max(max_wall_gate, diag['endpoint_wall_velocity_mismatch_m_s'])
        corrected += int(obj['corrected']); old_u, old_f, old_x, old_wall = u, force, x, wall
    assert max_solid_error < 1e-28 and max_fluid_error < 1e-28 and max_temporal_error < 1e-28
    assert max_history_error < 1e-13 and max_wall_mesh_error < 1e-13
    assert max_wall_gate <= 1e-9 and max_power <= 1e-14
    result = {'trace_sha256': hashlib.sha256(raw).hexdigest(), 'steps': len(rows),
      'objective_step_velocity_tolerance_m_s': data['objective_step_velocity_tolerance_m_s'],
      'corrected_steps': corrected, 'max_admitted_secant_mismatch_m_s': max_mismatch,
      'max_endpoint_wall_mismatch_m_s': max_wall_gate, 'max_interface_power_gate_residual_w': max_power,
      'max_solid_work_j': max_solid_work, 'max_fluid_work_j': max_fluid_work,
      'max_temporal_work_mismatch_j': max_temporal_work,
      'sum_solid_work_j': total_solid_work, 'sum_fluid_work_j': total_fluid_work,
      'max_solid_work_reconstruction_error_j': max_solid_error, 'max_fluid_work_reconstruction_error_j': max_fluid_error,
      'max_temporal_work_reconstruction_error_j': max_temporal_error, 'max_wall_history_reconstruction_error_m_s': max_history_error,
      'max_wall_mesh_error_m_s': max_wall_mesh_error,
      'scope': 'Independent work and wall-history arithmetic for the synthetic fixture; not proof of time convergence or physiological accuracy.'}
    Path(sys.argv[2]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('independent interface work and wall-history audit passed')


if __name__ == '__main__':
    main()
