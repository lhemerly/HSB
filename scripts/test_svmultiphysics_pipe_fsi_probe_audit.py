#!/usr/bin/env python3
"""Exercise the pipe FSI auditor with an exact rigid translation and mutations."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    edges = {(0, 1): 4, (0, 2): 5, (0, 3): 6, (1, 2): 7, (1, 3): 8, (2, 3): 9}
    faces = []
    for a, b, c in ((0, 1, 2), (0, 1, 3), (0, 2, 3), (1, 2, 3)):
        faces.append({'fluid_nodes': [a, b, c, edges[(a, b)], edges[(a, c)], edges[(b, c)]],
                      'solid_vertices': [a, b, c], 'weights': [[1, 0, 0], [0, 1, 0], [0, 0, 1]]})
    dt, displacement = 1e-4, 1e-7
    acceleration, velocity = 4*displacement/dt**2, 2*displacement/dt
    force = acceleration/24
    diag = {'iterations': 2, 'displacement_residual': 0.0, 'pressure_iteration_change': 1.0,
            'wall_velocity_mismatch': 0.0, 'solid_energy_residual': 0.0, 'interface_power_residual': 0.0,
            'energy_balance_residual': 0.0, 'energy_balance_scale': 1.0, 'minimum_mesh_jacobian_ratio': 1.0,
            'fluid_algebraic_residual': 1e-10, 'fluid_sparse_iterations': 1}
    trace = {'schema':'heart-svmultiphysics-pipe-fsi-probe-v1', 'completed':True,
             'coupling_method':'fixed', 'maximum_iterations':20,
             'physical_units_verified':False, 'external_solver_comparison':False,
             'dt':dt, 'density':1.0, 'young_modulus':1e7, 'poisson_ratio':0.3, 'solid_time':dt,
             'solid_vertices':4, 'solid_cells_count':1, 'fluid_vertices':4, 'fluid_nodes':10,
             'solid_points':[[0,0,0],[1,0,0],[0,1,0],[0,0,1]], 'solid_cells':[[0,1,2,3]],
             'fixed_dofs':[[i,2] for i in range(4)], 'fixed_dof_count':4,
             'interface_faces':faces, 'interface_faces_count':len(faces), 'lumped_mass':[1/24]*4,
             'solid_displacement':[[displacement,0,0] for _ in range(4)],
             'solid_velocity':[[velocity,0,0] for _ in range(4)],
             'solid_acceleration':[[acceleration,0,0] for _ in range(4)],
             'solid_force':[[force,0,0] for _ in range(4)],
             'fluid_velocity':[[1,0,0] for _ in range(10)], 'fluid_pressure':[0]*4,
             'stage_reaction':[[-force,0,0] for _ in range(4)]+[[0,0,0] for _ in range(6)],
             'diagnostics':diag}
    auditor = Path(__file__).with_name('audit_svmultiphysics_pipe_fsi_probe.py')
    with tempfile.TemporaryDirectory(prefix='heart-fsi-audit-test-') as temporary:
        directory = Path(temporary)
        for name in ('valid', 'valid_aitken', 'valid_multisecant', 'valid_filtered', 'valid_multisecant_50', 'valid_multisecant_80', 'bad_iteration_budget', 'displacement', 'reaction', 'pressure_shape', 'mass', 'pressure_gate', 'displacement_gate', 'negative_displacement', 'negative_pressure_change', 'negative_wall_mismatch', 'negative_fluid_residual'):
            data = copy.deepcopy(trace)
            if name == 'valid_aitken':
                data['coupling_method'], data['maximum_iterations'] = 'aitken', 30
                data['diagnostics']['iterations'] = 25
            if name == 'valid_multisecant':
                data['coupling_method'], data['maximum_iterations'] = 'multisecant', 30
                data['diagnostics']['iterations'] = 25
            if name == 'valid_filtered':
                data['coupling_method'], data['maximum_iterations'] = 'filtered_multisecant', 30
                data['diagnostics']['iterations'] = 25
            if name == 'valid_multisecant_50':
                data['coupling_method'], data['maximum_iterations'] = 'multisecant_50', 50
                data['diagnostics']['iterations'] = 45
            if name == 'valid_multisecant_80':
                data['coupling_method'], data['maximum_iterations'] = 'multisecant_80', 80
                data['diagnostics']['iterations'] = 75
            if name == 'bad_iteration_budget': data['maximum_iterations'] = 30
            if name == 'displacement': data['solid_displacement'][0][0] += 1e-3
            if name == 'reaction': data['stage_reaction'][0][0] += 1e-3
            if name == 'pressure_shape': data['fluid_pressure'].pop()
            if name == 'mass': data['lumped_mass'][0] *= 2
            if name == 'pressure_gate': data['diagnostics']['pressure_iteration_change'] = 6.0
            if name == 'displacement_gate': data['diagnostics']['displacement_residual'] = 2e-9
            if name == 'negative_displacement': data['diagnostics']['displacement_residual'] = -1e-9
            if name == 'negative_pressure_change': data['diagnostics']['pressure_iteration_change'] = -1.0
            if name == 'negative_wall_mismatch': data['diagnostics']['wall_velocity_mismatch'] = -1e-9
            if name == 'negative_fluid_residual': data['diagnostics']['fluid_algebraic_residual'] = -1e-10
            path = directory / (name+'.json')
            path.write_text(json.dumps(data))
            result = subprocess.run([sys.executable, str(auditor), str(path), str(directory/(name+'-audit.json'))],
                                    capture_output=True, text=True, check=False)
            if (result.returncode == 0) != (name in ('valid', 'valid_aitken', 'valid_multisecant', 'valid_filtered', 'valid_multisecant_50', 'valid_multisecant_80')):
                raise RuntimeError(name + ': unexpected audit result: ' + result.stderr)
            print(name + (' accepted' if name in ('valid', 'valid_aitken', 'valid_multisecant', 'valid_filtered', 'valid_multisecant_50', 'valid_multisecant_80') else ' rejected'))


if __name__ == '__main__':
    main()
