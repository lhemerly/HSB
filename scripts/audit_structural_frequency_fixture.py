#!/usr/bin/env python3
"""Rebuild a P1 elasticity fixture and inspect its dry structural modes."""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np


def main():
    fixture_path, isolation, output = map(Path, sys.argv[1:4])
    fixture = json.loads(fixture_path.read_text())
    if fixture['schema'] != 'structural-frequency-fixture-v1':
        raise ValueError('wrong fixture schema')
    xyz = np.array(fixture['coordinates_m'], dtype=float)
    cells = np.array(fixture['cells'], dtype=int)
    density = fixture['density_kg_m3']
    young, poisson = fixture['young_modulus_pa'], fixture['poisson_ratio']
    mu = young / (2.0 * (1.0 + poisson))
    lame = young * poisson / ((1.0 + poisson) * (1.0 - 2.0 * poisson))
    mass = np.zeros(len(xyz))
    stiffness = np.zeros((3 * len(xyz), 3 * len(xyz)))
    for cell in cells:
        p = xyz[cell]
        inverse = np.linalg.inv(np.column_stack((np.ones(4), p)))
        gradient = inverse[1:, :].T
        volume = abs(np.linalg.det((p[1:] - p[0]).T)) / 6.0
        mass[cell] += density * volume / 4.0
        for a in range(4):
            for b in range(4):
                dot = float(gradient[a] @ gradient[b])
                for i in range(3):
                    for j in range(3):
                        stiffness[3*cell[a]+i, 3*cell[b]+j] += volume * (
                            lame * gradient[a,i] * gradient[b,j]
                            + mu * (gradient[a,j] * gradient[b,i] + (dot if i==j else 0.0)))
    reference = np.array(fixture['stiffness_columns_n_per_m']).T
    mass_error = np.max(np.abs(mass - fixture['mass_kg'])) / np.max(mass)
    stiffness_error = np.max(np.abs(stiffness - reference)) / np.max(np.abs(stiffness))
    symmetry_error = np.max(np.abs(stiffness - stiffness.T)) / np.max(np.abs(stiffness))
    if max(mass_error, stiffness_error, symmetry_error) > 1e-12:
        raise ValueError('independent assembly disagrees with exported fixture')
    fixed = set(fixture['fixed_dofs'])
    free = np.array([i for i in range(3*len(xyz)) if i not in fixed])
    free_mass = np.repeat(mass, 3)[free]
    matrix = stiffness[np.ix_(free,free)] / np.sqrt(np.outer(free_mass,free_mass))
    values, vectors = np.linalg.eigh(matrix)
    if np.min(values) <= 0: raise ValueError('nonpositive constrained eigenvalue')
    omega = np.sqrt(values)
    residual = np.linalg.norm(matrix @ vectors - vectors * values) / np.linalg.norm(matrix)
    bound = fixture['frequency_upper_bound_rad_s']
    row_bound = math.sqrt(np.max(np.sum(np.abs(matrix),axis=1)))
    if bound < omega.max() * (1. - 1e-12) or bound < row_bound * (1. - 1e-12) or residual > 1e-12:
        raise ValueError('spectral bound or eigenproblem failed')
    prior_run = json.loads((isolation/'run.json').read_text())
    if not prior_run['workspace_sources_unchanged']:
        raise ValueError('prior workspace changed during its run')
    for n in (8, 16, 32, 64):
        name = f'fine-{n}.json'
        if hashlib.sha256((isolation/name).read_bytes()).hexdigest() != prior_run['result_sha256'][name]:
            raise ValueError('prior coupled result hash mismatch')
    prior = prior_run['workspace_source_sha256']
    dynamics = Path('crates/hemo-mechanics/src/dynamics.rs').read_text()
    a = dynamics.index('    /// Conservative upper bound on the largest angular frequency')
    b = dynamics.index('    /// Initializes a state at time zero',a)
    original = hashlib.sha256((dynamics[:a-1]+dynamics[b:]).encode()).hexdigest()
    if original != prior['crates/hemo-mechanics/src/dynamics.rs']:
        raise ValueError('prior dynamics source differs beyond the diagnostic')
    changed=[]
    for name, sha in prior.items():
        if '/src/' not in name and not name.endswith('Cargo.toml') and name != 'Cargo.lock': continue
        if name=='crates/hemo-mechanics/src/dynamics.rs': continue
        path=Path(name)
        if not path.exists() or hashlib.sha256(path.read_bytes()).hexdigest()!=sha: changed.append(name)
    if changed: raise ValueError('prior runtime sources changed: '+', '.join(changed))
    cases=[json.loads((isolation/f'fine-{n}.json').read_text())['cases'][0] for n in (8,16,32,64)]
    displacement=[np.asarray(c['result']['solid_displacement_m']).reshape(-1)[free] for c in cases]
    modal=[]
    for first,second in zip(displacement,displacement[1:]):
        coefficient=vectors.T @ (np.sqrt(free_mass)*(second-first))
        squared=coefficient**2
        if squared.sum()==0: raise ValueError('zero modal difference')
        mode=int(np.argmax(squared))
        modal.append({'dominant_mode_index':mode,'uncoupled_frequency_rad_s':float(omega[mode]),
            'mass_norm_fraction':float(squared[mode]/squared.sum()), 'mass_norm':float(np.sqrt(squared.sum()))})
    report={'scope':'dry, fixed-reference, undamped structural modes; not coupled fluid-structure eigenfrequencies or exact simulation errors',
        'relative_mass_assembly_error':float(mass_error),'relative_stiffness_assembly_error':float(stiffness_error),
        'relative_stiffness_symmetry_error':float(symmetry_error),'relative_eigen_residual':float(residual),
        'free_dofs':len(free),'frequencies_rad_s':omega.tolist(),'periods_s':(2*np.pi/omega).tolist(),
        'largest_frequency_rad_s':float(omega.max()),'assembled_row_sum_bound_rad_s':row_bound,
        'reported_element_row_sum_bound_rad_s':bound,
        'time_grids':[{'steps':n,'dt_s':.0004/n,'max_omega_dt':float(omega.max()*.0004/n),
                       'steps_per_shortest_dry_period':float(2*np.pi/(omega.max()*.0004/n))} for n in (1,2,4,8,16,32,64)],
        'successive_coupled_displacement_differences_projected_onto_dry_modes':modal,
        'prior_runtime_sources_match_except_added_diagnostic':True}
    output.write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':main()
