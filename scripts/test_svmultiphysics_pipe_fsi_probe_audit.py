#!/usr/bin/env python3
"""Exercise the pipe FSI auditor with an exact rigid translation and mutations."""
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def nonlinear_trace(data):
    data.update(coupling_method='multisecant_nonlinear_80', maximum_iterations=80,
                fluid_mode='nonlinear', warm_start=False, nonlinear_maximum_solves=10,
                nonlinear_absolute_defect=1e-15, nonlinear_relative_defect=1e-6,
                maximum_sparse_work=80_000_000_000_000,
                maximum_structural_cell_applications=16_000_000_000,
                maximum_harmonic_cell_applications=8_100_000_000,
                maximum_total_jacobian_subintervals=80_000_000)
    data['diagnostics'].update(nonlinear_solves=3, nonlinear_defect=1e-9, nonlinear_scale=0.01)
    return data


def backflow_trace(data):
    nonlinear_trace(data)
    data.update(coupling_method='multisecant_backflow_80', backflow_coefficient=0.2,
                backflow_boundary_tag='start', backflow_face_count=2, backflow_faces=[0, 1])
    return data


def strict_trace(data):
    data.update(coupling_method='multisecant_strict_80', maximum_iterations=80,
                warm_start=True, multisecant_step_limit=0.5, fluid_sparse_relative_tolerance=1e-9,
                absolute_displacement_tolerance_m=1e-9, relative_displacement_tolerance=0.)
    data['final_coupling_guess'] = copy.deepcopy(data['solid_displacement'])
    return data


def continuity_trace(data):
    strict_trace(data)
    data.update(coupling_method='multisecant_continuity_80', fluid_sparse_relative_tolerance=1e-11,
                weak_continuity_absolute=1e-10, weak_continuity_relative=1e-7)
    return data


def backflow_continuity_trace(data):
    continuity_trace(data)
    backflow_trace(data)
    data['coupling_method'] = 'multisecant_backflow_continuity_80'
    return data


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
        for name in ('valid', 'relative', 'absolute', 'boolean', 'warm', 'step_limit', 'residual', 'guess', 'missing_guess', 'reported_mismatch'):
            data = strict_trace(copy.deepcopy(trace))
            if name == 'relative': data['relative_displacement_tolerance'] = 1e-6
            if name == 'absolute': data['absolute_displacement_tolerance_m'] = 2e-9
            if name == 'boolean': data['relative_displacement_tolerance'] = False
            if name == 'warm': data['warm_start'] = False
            if name == 'step_limit': data['multisecant_step_limit'] = 0.1
            if name == 'residual': data['diagnostics']['displacement_residual'] = 1.3133308919555109e-9
            if name == 'guess': data['final_coupling_guess'][0][0] += 2e-9
            if name == 'missing_guess': del data['final_coupling_guess']
            if name == 'reported_mismatch': data['diagnostics']['displacement_residual'] = 2e-10
            path = directory / ('strict-'+name+'.json')
            path.write_text(json.dumps(data))
            result = subprocess.run([sys.executable, str(auditor), str(path), str(directory/('strict-'+name+'-audit.json'))],
                                    capture_output=True, text=True, check=False)
            if (result.returncode == 0) != (name == 'valid'):
                raise RuntimeError('strict '+name+': '+result.stderr)
            print('strict_'+name+(' accepted' if name == 'valid' else ' rejected'))
        for name in ('valid', 'absolute', 'relative', 'missing', 'sparse'):
            data = continuity_trace(copy.deepcopy(trace))
            if name == 'absolute': data['weak_continuity_absolute'] = 1e-9
            if name == 'relative': data['weak_continuity_relative'] = 1e-6
            if name == 'missing': del data['weak_continuity_relative']
            if name == 'sparse': data['fluid_sparse_relative_tolerance'] = 1e-9
            path = directory / ('continuity-'+name+'.json')
            path.write_text(json.dumps(data))
            result = subprocess.run([sys.executable, str(auditor), str(path), str(directory/('continuity-'+name+'-audit.json'))],
                                    capture_output=True, text=True, check=False)
            if (result.returncode == 0) != (name == 'valid'):
                raise RuntimeError('continuity '+name+': '+result.stderr)
            print('continuity_'+name+(' accepted' if name == 'valid' else ' rejected'))
        for mode in ('filtered_continuity_80', 'reused_filtered_continuity_80'):
            for mutation in ('valid', 'reuse', 'missing_reuse', 'depth', 'filter'):
                data = continuity_trace(copy.deepcopy(trace))
                data.update(coupling_method=mode,
                            filtered_history_reused=mode.startswith('reused_'),
                            filtered_history_depth=6, filtered_history_tolerance=1e-3)
                if mutation == 'reuse': data['filtered_history_reused'] = not data['filtered_history_reused']
                if mutation == 'missing_reuse': del data['filtered_history_reused']
                if mutation == 'depth': data['filtered_history_depth'] = 5
                if mutation == 'filter': data['filtered_history_tolerance'] = 1e-2
                path = directory / (mode + '-' + mutation + '.json')
                path.write_text(json.dumps(data))
                result = subprocess.run([sys.executable, str(auditor), str(path), str(path) + '-audit.json'],
                                        capture_output=True, text=True, check=False)
                if (result.returncode == 0) != (mutation == 'valid'):
                    raise RuntimeError(mode + ' ' + mutation + ': ' + result.stderr)
                print(mode + '_' + mutation + (' accepted' if mutation == 'valid' else ' rejected'))
        for name in ('valid', 'wrong_mode', 'warm', 'bad_budget', 'too_many_solves', 'negative_defect',
                     'excess_defect', 'nonfinite_defect', 'bad_scale', 'changed_tolerance'):
            data = nonlinear_trace(copy.deepcopy(trace))
            if name == 'wrong_mode': data['fluid_mode'] = 'stokes'
            if name == 'warm': data['warm_start'] = True
            if name == 'bad_budget': data['nonlinear_maximum_solves'] = 9
            if name == 'too_many_solves': data['diagnostics']['nonlinear_solves'] = 11
            if name == 'negative_defect': data['diagnostics']['nonlinear_defect'] = -1e-9
            if name == 'excess_defect': data['diagnostics']['nonlinear_defect'] = 1e-7
            if name == 'nonfinite_defect': data['diagnostics']['nonlinear_defect'] = float('nan')
            if name == 'bad_scale': data['diagnostics']['nonlinear_scale'] = -1
            if name == 'changed_tolerance': data['nonlinear_relative_defect'] = 1e-4
            path = directory / ('nonlinear-'+name+'.json')
            path.write_text(json.dumps(data))
            result = subprocess.run([sys.executable, str(auditor), str(path), str(directory/('nonlinear-'+name+'-audit.json'))],
                                    capture_output=True, text=True, check=False)
            if (result.returncode == 0) != (name == 'valid'):
                raise RuntimeError('nonlinear '+name+': '+result.stderr)
            print('nonlinear_'+name+(' accepted' if name == 'valid' else ' rejected'))
        for name in ('valid', 'wrong_coefficient', 'wrong_tag', 'duplicate_face', 'wrong_count', 'missing_faces'):
            data = backflow_trace(copy.deepcopy(trace))
            if name == 'wrong_coefficient': data['backflow_coefficient'] = 0.3
            if name == 'wrong_tag': data['backflow_boundary_tag'] = 'end'
            if name == 'duplicate_face': data['backflow_faces'] = [0, 0]
            if name == 'wrong_count': data['backflow_face_count'] = 3
            if name == 'missing_faces': del data['backflow_faces']
            path = directory/('backflow-'+name+'.json')
            path.write_text(json.dumps(data))
            result = subprocess.run([sys.executable, str(auditor), str(path), str(directory/('backflow-'+name+'-audit.json'))],
                                    capture_output=True, text=True, check=False)
            if (result.returncode == 0) != (name == 'valid'):
                raise RuntimeError('backflow '+name+': '+result.stderr)
            print('backflow_'+name+(' accepted' if name == 'valid' else ' rejected'))
        for name in ('valid', 'missing_continuity', 'loose_sparse', 'warm_start', 'wrong_backflow', 'bad_displacement'):
            data = backflow_continuity_trace(copy.deepcopy(trace))
            if name == 'missing_continuity': del data['weak_continuity_absolute']
            if name == 'loose_sparse': data['fluid_sparse_relative_tolerance'] = 1e-9
            if name == 'warm_start': data['warm_start'] = True
            if name == 'wrong_backflow': data['backflow_coefficient'] = 0.3
            if name == 'bad_displacement': data['final_coupling_guess'][0][0] += 2e-9
            path = directory/('backflow-continuity-'+name+'.json')
            path.write_text(json.dumps(data))
            result = subprocess.run([sys.executable, str(auditor), str(path), str(directory/('backflow-continuity-'+name+'-audit.json'))],
                                    capture_output=True, text=True, check=False)
            if (result.returncode == 0) != (name == 'valid'):
                raise RuntimeError('backflow continuity '+name+': '+result.stderr)
            print('backflow_continuity_'+name+(' accepted' if name == 'valid' else ' rejected'))
        previous_path = directory / 'sequence-previous.json'
        previous = copy.deepcopy(trace)
        previous['step_index'] = 1
        previous['old_fluid_time'], previous['endpoint_fluid_time'] = 0.0, dt
        for name in ('old_solid_displacement', 'old_solid_velocity', 'old_solid_acceleration', 'old_solid_force'):
            previous[name] = [[0, 0, 0] for _ in range(4)]
        previous['fluid_reference_points'] = copy.deepcopy(trace['solid_points'])
        previous['old_fluid_velocity'] = [[0, 0, 0] for _ in range(10)]
        previous['old_fluid_pressure'] = [0]*4
        previous['old_fluid_momentum_residual'] = [[0, 0, 0] for _ in range(10)]
        previous['old_fluid_points'] = copy.deepcopy(previous['fluid_reference_points'])
        previous['endpoint_fluid_momentum_residual'] = [[0, 0, 0] for _ in range(10)]
        previous['endpoint_fluid_points'] = copy.deepcopy(previous['fluid_reference_points'])
        previous['initial_mesh_velocity'] = [[0, 0, 0] for _ in range(4)]
        previous['endpoint_mesh_velocity'] = [[0, 0, 0] for _ in range(4)]
        previous_path.write_text(json.dumps(previous))
        first_result = subprocess.run([sys.executable, str(auditor), str(previous_path), str(directory/'sequence-previous-audit.json')],
                                      capture_output=True, text=True, check=False)
        if first_result.returncode != 0:
            raise RuntimeError('sequence previous: ' + first_result.stderr)
        for name in ('sequence_valid', 'sequence_missing_previous', 'sequence_bad_old_state',
                     'sequence_bad_old_fluid', 'sequence_bad_old_mesh', 'sequence_bad_old_momentum', 'sequence_wrong_fluid_time',
                     'sequence_wrong_time', 'sequence_wrong_mesh', 'sequence_wrong_previous_step',
                     'sequence_bad_mesh_velocity', 'sequence_missing_mesh_velocity'):
            data = copy.deepcopy(previous)
            data['step_index'], data['solid_time'] = 2, 2*dt
            data['old_fluid_time'], data['endpoint_fluid_time'] = dt, 2*dt
            for old, current in (('old_solid_displacement','solid_displacement'),
                                 ('old_solid_velocity','solid_velocity'),
                                 ('old_solid_acceleration','solid_acceleration'),
                                 ('old_solid_force','solid_force')):
                data[old] = copy.deepcopy(trace[current])
            data['solid_displacement'] = [[5*displacement, 0, 0] for _ in range(4)]
            data['solid_velocity'] = [[3*velocity, 0, 0] for _ in range(4)]
            data['old_fluid_velocity'] = copy.deepcopy(previous['fluid_velocity'])
            data['old_fluid_pressure'] = copy.deepcopy(previous['fluid_pressure'])
            data['old_fluid_momentum_residual'] = copy.deepcopy(previous['endpoint_fluid_momentum_residual'])
            data['old_fluid_points'] = copy.deepcopy(previous['endpoint_fluid_points'])
            if name == 'sequence_bad_old_state': data['old_solid_displacement'][0][0] += 1e-8
            if name == 'sequence_bad_old_fluid': data['old_fluid_velocity'][0][0] += 1e-8
            if name == 'sequence_bad_old_mesh': data['old_fluid_points'][0][0] += 1e-8
            if name == 'sequence_bad_old_momentum': data['old_fluid_momentum_residual'][0][0] += 1e-8
            if name == 'sequence_wrong_fluid_time': data['old_fluid_time'] += dt
            if name == 'sequence_wrong_time': data['solid_time'] += dt
            if name == 'sequence_wrong_mesh': data['solid_points'][1][0] += 0.1
            if name == 'sequence_wrong_previous_step': data['step_index'], data['solid_time'] = 3, 3*dt
            if name == 'sequence_bad_mesh_velocity': data['endpoint_mesh_velocity'][0][0] = 1.
            if name == 'sequence_missing_mesh_velocity': del data['initial_mesh_velocity']
            path = directory / (name+'.json')
            path.write_text(json.dumps(data))
            command = [sys.executable, str(auditor), str(path), str(directory/(name+'-audit.json'))]
            if name != 'sequence_missing_previous': command += ['--previous', str(previous_path)]
            result = subprocess.run(command, capture_output=True, text=True, check=False)
            expected = name == 'sequence_valid'
            if (result.returncode == 0) != expected:
                raise RuntimeError(name + ': unexpected audit result: ' + result.stderr)
            print(name + (' accepted' if expected else ' rejected'))
        sequence_directory = directory / 'sequence'
        sequence_directory.mkdir()
        last = None
        for index in range(1, 6):
            data = copy.deepcopy(previous)
            data['step_index'], data['solid_time'] = index, index*dt
            data['old_fluid_time'], data['endpoint_fluid_time'] = (index-1)*dt, index*dt
            if last is not None:
                for old, current in (('old_solid_displacement','solid_displacement'),
                                     ('old_solid_velocity','solid_velocity'),
                                     ('old_solid_acceleration','solid_acceleration'),
                                     ('old_solid_force','solid_force')):
                    data[old] = copy.deepcopy(last[current])
                for old, current in (('old_fluid_velocity','fluid_velocity'),
                                     ('old_fluid_pressure','fluid_pressure'),
                                     ('old_fluid_momentum_residual','endpoint_fluid_momentum_residual'),
                                     ('old_fluid_points','endpoint_fluid_points')):
                    data[old] = copy.deepcopy(last[current])
            data['solid_displacement'] = [[(2*index*index-2*index+1)*displacement, 0, 0] for _ in range(4)]
            data['solid_velocity'] = [[(2*index-1)*velocity, 0, 0] for _ in range(4)]
            (sequence_directory / f'step-{index:03}.json').write_text(json.dumps(data))
            last = data
        manifest = {'schema':'heart-svmultiphysics-pipe-fsi-sequence-v1', 'completed':True,
                    'steps':[f'step-{i:03}.json' for i in range(1, 6)],
                    'physical_units_verified':False, 'external_solver_comparison':False}
        manifest_path = sequence_directory / 'manifest.json'
        manifest_path.write_text(json.dumps(manifest))
        sequence_auditor = Path(__file__).with_name('audit_svmultiphysics_pipe_fsi_sequence.py')
        valid_dir = directory/'sequence-audit-valid'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(valid_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode != 0:
            raise RuntimeError('five-step sequence: '+result.stderr)
        summary = json.loads((valid_dir/'summary.json').read_text())
        if summary['checks_passed'] is not True or len(summary['steps']) != 5:
            raise RuntimeError('five-step sequence summary mismatch')
        print('five_step_sequence accepted')
        for index in range(1, 6):
            path = sequence_directory/f'step-{index:03}.json'
            path.write_text(json.dumps(strict_trace(json.loads(path.read_text()))))
        manifest.update(absolute_displacement_tolerance_m=1e-9, relative_displacement_tolerance=0.)
        manifest_path.write_text(json.dumps(manifest))
        strict_dir = directory/'strict-sequence-audit-valid'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(strict_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode != 0 or json.loads((strict_dir/'summary.json').read_text()).get('relative_displacement_tolerance') != 0.:
            raise RuntimeError('strict five-step sequence: '+result.stderr)
        print('strict_five_step_sequence accepted')
        del manifest['relative_displacement_tolerance']
        manifest_path.write_text(json.dumps(manifest))
        mismatch_dir = directory/'strict-sequence-audit-mismatch'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(mismatch_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode == 0 or (mismatch_dir/'summary.json').exists():
            raise RuntimeError('manifest strict tolerance mismatch accepted')
        print('strict_manifest_mismatch rejected')
        manifest['relative_displacement_tolerance'] = 0.
        manifest.update(weak_continuity_absolute=1e-10, weak_continuity_relative=1e-7)
        manifest_path.write_text(json.dumps(manifest))
        for index in range(1, 6):
            path = sequence_directory/f'step-{index:03}.json'
            path.write_text(json.dumps(continuity_trace(json.loads(path.read_text()))))
        continuity_dir = directory/'continuity-sequence-audit-valid'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(continuity_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode != 0 or json.loads((continuity_dir/'summary.json').read_text()).get('weak_continuity_absolute') != 1e-10:
            raise RuntimeError('continuity five-step sequence: '+result.stderr)
        print('continuity_five_step_sequence accepted')
        del manifest['weak_continuity_relative']
        manifest_path.write_text(json.dumps(manifest))
        mismatch_dir = directory/'continuity-sequence-audit-mismatch'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(mismatch_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode == 0 or (mismatch_dir/'summary.json').exists():
            raise RuntimeError('manifest continuity mismatch accepted')
        print('continuity_manifest_mismatch rejected')
        del manifest['weak_continuity_absolute']
        del manifest['relative_displacement_tolerance']
        del manifest['absolute_displacement_tolerance_m']
        for index in range(1, 6):
            path = sequence_directory/f'step-{index:03}.json'
            data = json.loads(path.read_text())
            del data['absolute_displacement_tolerance_m']
            del data['relative_displacement_tolerance']
            del data['weak_continuity_absolute']
            del data['weak_continuity_relative']
            path.write_text(json.dumps(nonlinear_trace(data)))
        manifest['fluid_mode'] = 'nonlinear'
        manifest_path.write_text(json.dumps(manifest))
        nonlinear_dir = directory/'nonlinear-sequence-audit-valid'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(nonlinear_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode != 0 or json.loads((nonlinear_dir/'summary.json').read_text()).get('fluid_mode') != 'nonlinear':
            raise RuntimeError('nonlinear five-step sequence: '+result.stderr)
        print('nonlinear_five_step_sequence accepted')
        manifest['fluid_mode'] = 'stokes'
        manifest_path.write_text(json.dumps(manifest))
        mismatch_dir = directory/'nonlinear-sequence-audit-mismatch'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(mismatch_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode == 0 or (mismatch_dir/'summary.json').exists():
            raise RuntimeError('manifest fluid mode mismatch accepted')
        print('nonlinear_manifest_mismatch rejected')
        manifest['fluid_mode'] = 'nonlinear'
        manifest_path.write_text(json.dumps(manifest))
        for index in range(1, 6):
            path = sequence_directory/f'step-{index:03}.json'
            path.write_text(json.dumps(backflow_trace(json.loads(path.read_text()))))
        manifest.update(backflow_coefficient=0.2, backflow_boundary_tag='start')
        manifest_path.write_text(json.dumps(manifest))
        backflow_dir = directory/'backflow-sequence-audit-valid'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(backflow_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode != 0 or json.loads((backflow_dir/'summary.json').read_text()).get('backflow_coefficient') != 0.2:
            raise RuntimeError('backflow five-step sequence: '+result.stderr)
        print('backflow_five_step_sequence accepted')
        del manifest['backflow_coefficient']
        del manifest['backflow_boundary_tag']
        manifest_path.write_text(json.dumps(manifest))
        mismatch_dir = directory/'backflow-sequence-audit-mismatch'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(mismatch_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode == 0 or (mismatch_dir/'summary.json').exists():
            raise RuntimeError('manifest backflow mismatch accepted')
        print('backflow_manifest_mismatch rejected')
        manifest.update(backflow_coefficient=0.2, backflow_boundary_tag='start')
        manifest.update(absolute_displacement_tolerance_m=1e-9, relative_displacement_tolerance=0.,
                        weak_continuity_absolute=1e-10, weak_continuity_relative=1e-7)
        for index in range(1, 6):
            path = sequence_directory/f'step-{index:03}.json'
            path.write_text(json.dumps(backflow_continuity_trace(json.loads(path.read_text()))))
        manifest_path.write_text(json.dumps(manifest))
        guarded_dir = directory/'backflow-continuity-sequence-valid'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(guarded_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode != 0 or json.loads((guarded_dir/'summary.json').read_text()).get('weak_continuity_absolute') != 1e-10:
            raise RuntimeError('backflow continuity sequence: '+result.stderr)
        print('backflow_continuity_five_step_sequence accepted')
        manifest['weak_continuity_absolute'] = 1e-9
        manifest_path.write_text(json.dumps(manifest))
        guarded_mismatch_dir = directory/'backflow-continuity-sequence-mismatch'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(guarded_mismatch_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode == 0 or (guarded_mismatch_dir/'summary.json').exists():
            raise RuntimeError('backflow continuity manifest mismatch accepted')
        print('backflow_continuity_manifest_mismatch rejected')
        manifest['weak_continuity_absolute'] = 1e-10
        manifest_path.write_text(json.dumps(manifest))
        broken = sequence_directory/'step-004.json'
        data = json.loads(broken.read_text())
        data['old_fluid_momentum_residual'][0][0] += 1e-8
        broken.write_text(json.dumps(data))
        invalid_dir = directory/'sequence-audit-invalid'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(invalid_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode == 0 or (invalid_dir/'summary.json').exists():
            raise RuntimeError('broken sequence incorrectly accepted')
        print('five_step_broken_link rejected')
        manifest['completed'] = False
        manifest_path.write_text(json.dumps(manifest))
        incomplete_dir = directory/'sequence-audit-incomplete'
        result = subprocess.run([sys.executable, str(sequence_auditor), str(sequence_directory), str(incomplete_dir)],
                                capture_output=True, text=True, check=False)
        if result.returncode == 0 or (incomplete_dir/'summary.json').exists():
            raise RuntimeError('incomplete sequence incorrectly accepted')
        print('five_step_incomplete rejected')


if __name__ == '__main__':
    main()
