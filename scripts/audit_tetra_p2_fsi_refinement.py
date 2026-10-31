#!/usr/bin/env python3
"""Reconstruct moving-face flux, volume, and interface-work ledgers."""
import json
import sys
from pathlib import Path

import numpy as np
from audit_tetra_p2_duct import edge_map, face_rule
from audit_tetra_oseen_volume import quadrature
from audit_tetra_p2 import basis
from audit_tetra_p2_reaction import integrate as reconstruct_momentum


def volume(points, cells):
    return sum(abs(np.linalg.det(np.column_stack((np.ones(4),points[ids]))))/6 for ids in cells)


def solid_energy(fixture, displacement, velocity):
    points = np.asarray(fixture['solid_vertices'])
    cells = np.asarray(fixture['solid_cells'])
    mass = np.zeros(len(points))
    young,nu = fixture['solid_young_modulus'],fixture['solid_poisson_ratio']
    mu = young/(2*(1+nu))
    lame = young*nu/((1+nu)*(1-2*nu))
    strain_energy = 0.
    for ids in cells:
        matrix = np.column_stack((np.ones(4),points[ids]))
        cell_volume = abs(np.linalg.det(matrix))/6
        gradients = np.linalg.inv(matrix)[1:,:].T
        gradient = displacement[ids].T@gradients
        strain = (gradient+gradient.T)/2
        strain_energy += cell_volume*(0.5*lame*np.trace(strain)**2+mu*np.sum(strain*strain))
        mass[ids] += fixture['solid_density']*cell_volume/4
    return float(strain_energy+0.5*np.sum(mass[:,None]*velocity*velocity))


def fluid_energy(fixture,step,dt):
    old = np.asarray(step['old_vertices'])
    end = np.asarray(step['vertices'])
    cells = np.asarray(step['cells'])
    local = np.asarray(step['cell_nodes'])
    old_v = np.asarray(step['old_fluid_velocity'])
    current_v = np.asarray(step['fluid_velocity'])
    stage_v = np.asarray(step['stage_fluid_velocity'])
    theta = .5 if fixture['time_scheme']=='midpoint' else 1.
    w_vertices = (1-theta)*np.asarray(step['mesh_velocity_initial'])+theta*np.asarray(step['mesh_velocity_final'])
    pressure = np.asarray(step['stage_fluid_pressure'])
    rho,mu = fixture['fluid_density'],fixture['fluid_viscosity']
    lam,weights = quadrature(8)
    result = dict(old_fluid_kinetic=0.,old_fluid_kinetic_mapped=0.,new_fluid_kinetic=0.,
                  backward_euler_dissipation=0.,viscous_power=0.,convection_power=0.,pressure_power=0.)
    for ids,nodes in zip(cells,local):
        old_matrix = np.column_stack((np.ones(4),old[ids]))
        end_matrix = np.column_stack((np.ones(4),end[ids]))
        old_volume = abs(np.linalg.det(old_matrix))/6
        end_volume = abs(np.linalg.det(end_matrix))/6
        gradients = np.linalg.inv(end_matrix)[1:,:].T
        shape,grad = basis(lam,gradients)
        old_value = shape@old_v[nodes]
        current_value = shape@current_v[nodes]
        stage_value = shape@stage_v[nodes]
        mesh_value = lam@w_vertices[ids]
        gradient = np.einsum('ik,qij->qkj',stage_v[nodes],grad)
        result['old_fluid_kinetic'] += .5*rho*old_volume*np.dot(weights,np.sum(old_value**2,axis=1))
        result['old_fluid_kinetic_mapped'] += .5*rho*end_volume*np.dot(weights,np.sum(old_value**2,axis=1))
        result['new_fluid_kinetic'] += .5*rho*end_volume*np.dot(weights,np.sum(current_value**2,axis=1))
        result['backward_euler_dissipation'] += (theta-.5)*rho*end_volume*np.dot(weights,np.sum((current_value-old_value)**2,axis=1))
        result['viscous_power'] += mu*end_volume*np.dot(weights,np.sum(gradient**2,axis=(1,2)))
        adv = np.einsum('qkj,qj->qk',gradient,-mesh_value)
        result['convection_power'] += rho*end_volume*np.dot(weights,np.sum(stage_value*adv,axis=1))
        result['pressure_power'] -= end_volume*np.dot(weights,(lam@pressure[ids])*np.trace(gradient,axis1=1,axis2=2))
    residual = np.asarray(step['stage_momentum_residual'])
    result['momentum_residual_power'] = float(np.sum(residual*stage_v))
    result['body_force_power'] = 0.
    return {k:float(v) for k,v in result.items()}


def audit_step(fixture,step,dt):
    old = np.asarray(step['old_vertices'])
    end = np.asarray(step['vertices'])
    cells = np.asarray(step['cells'])
    local = np.asarray(step['cell_nodes'])
    old_v = np.asarray(step['old_fluid_velocity'])
    end_v = np.asarray(step['fluid_velocity'])
    stage_v = np.asarray(step['stage_fluid_velocity'])
    mesh_initial = np.asarray(step['mesh_velocity_initial'])
    mesh_final = np.asarray(step['mesh_velocity_final'])
    theta = .5 if fixture['time_scheme']=='midpoint' else 1.
    delta = end-old
    first = dt*mesh_initial
    second = delta-first
    edges = edge_map(cells,local)
    face_shape,face_weight = face_rule(8)
    x,w = np.polynomial.legendre.leggauss(8)
    x,w = (x+1.)/2.,w/2.
    port = set(step['port_faces'])
    stage_pressure = (1-theta)*np.asarray(step['old_port_pressure'])+theta*np.asarray(step['port_pressure'])
    port_pressure = dict(zip(step['port_faces'],stage_pressure))
    max_flux_error = 0.
    max_swept_error = 0.
    max_exchange_error = 0.
    all_exchange = 0.
    port_exchange = 0.
    endpoint_port_exchange = 0.
    traction_power = 0.
    for i,(face,old_face,reported) in enumerate(zip(step['boundary_faces'],step['old_boundary_faces'],step['boundary_exchange'])):
        vertices = face['vertices']
        assert vertices == old_face['vertices'] and reported['face'] == i
        indices = [*vertices,edges[tuple(sorted((vertices[0],vertices[1])))],
                   edges[tuple(sorted((vertices[0],vertices[2])))],edges[tuple(sorted((vertices[1],vertices[2])))]]
        area_vector = np.cross(end[vertices[1]]-end[vertices[0]],end[vertices[2]]-end[vertices[0]])/2.
        old_area_vector = np.cross(old[vertices[1]]-old[vertices[0]],old[vertices[2]]-old[vertices[0]])/2.
        assert np.dot(area_vector,face['normal'])>0 and np.dot(old_area_vector,old_face['normal'])>0
        q0 = np.dot(face_weight,(face_shape@old_v[indices])@old_area_vector)
        q1 = np.dot(face_weight,(face_shape@end_v[indices])@area_vector)
        swept = 0.
        for t,weight in zip(x,w):
            points = old[vertices]+t*first[vertices]+t*t*second[vertices]
            derivative = first[vertices]+2*t*second[vertices]
            swept += weight*np.dot(np.mean(derivative,axis=0),np.cross(points[1]-points[0],points[2]-points[0])/2.)
        relative = 0.5*dt*(q0+q1)-swept
        all_exchange += relative
        if i in port:
            port_exchange += relative
            endpoint_port_exchange += dt*q1-swept
            q_stage = np.dot(face_weight,(face_shape@stage_v[indices])@area_vector)
            traction_power -= port_pressure[i]*q_stage
        max_flux_error = max(max_flux_error,abs(q0-reported['initial_flux']),abs(q1-reported['flux']))
        max_swept_error = max(max_swept_error,abs(swept-reported['swept']))
        max_exchange_error = max(max_exchange_error,abs(relative-reported['relative_volume']))
    delta_volume = volume(end,cells)-volume(old,cells)
    old_displacement = np.asarray(step['old_solid_displacement'])
    displacement = np.asarray(step['solid_displacement'])
    old_force = np.asarray(step['old_solid_force'])
    solid_force = np.asarray(step['solid_force'])
    structural_work = float(np.sum(0.5*(old_force+solid_force)*(displacement-old_displacement)))
    p2_mesh_velocity = np.empty_like(end_v)
    mesh_stage = (1-theta)*mesh_initial+theta*mesh_final
    p2_mesh_velocity[:len(end)] = mesh_stage
    for (a,b),index in edges.items():
        p2_mesh_velocity[index] = 0.5*(mesh_stage[a]+mesh_stage[b])
    reaction_nodes = np.asarray(step['reaction_nodes'],dtype=int)
    reaction_force = np.asarray(step['reaction_force'])
    endpoint_work = dt*float(np.sum(reaction_force*stage_v[reaction_nodes]))
    force_error = float(np.max(abs(np.sum(reaction_force,axis=0)-np.sum((1-theta)*old_force+theta*solid_force,axis=0))))
    traction = [(-p*np.asarray(step['boundary_faces'][i]['normal'])).tolist()
                for i,p in zip(step['port_faces'],stage_pressure)]
    momentum_input = {'vertices':step['vertices'],'cells':step['cells'],'cell_nodes':step['cell_nodes'],
        'velocity':step['fluid_velocity'],'initial_velocity':step['old_fluid_velocity'],
        'mesh_velocity':p2_mesh_velocity,'body_force':np.zeros_like(end_v),'pressure':step['stage_fluid_pressure'],
        'rho':fixture['fluid_density'],'mu':fixture['fluid_viscosity'],'dt':dt,
        'traction_faces':step['port_faces'],'traction':traction,'boundary_faces':step['boundary_faces']}
    independently_reconstructed,_ = reconstruct_momentum(momentum_input,8,mode='stokes',theta=theta)
    reaction_residual_error = float(np.max(abs(independently_reconstructed-np.asarray(step['stage_momentum_residual']))))
    selected_reaction_error = float(np.max(abs(reaction_force+independently_reconstructed[reaction_nodes])))
    energy = fluid_energy(fixture,step,dt)
    energy['traction_power'] = float(traction_power)
    energy['old_solid'] = solid_energy(fixture,old_displacement,np.asarray(step['old_solid_velocity']))
    energy['new_solid'] = solid_energy(fixture,displacement,np.asarray(step['solid_velocity']))
    energy['mesh_transport'] = energy['old_fluid_kinetic_mapped']-energy['old_fluid_kinetic']
    residual = np.asarray(step['stage_momentum_residual'])
    fixed_nodes = np.zeros(len(end_v),dtype=bool)
    fixed_nodes[np.asarray(step['fixed_velocity_nodes'],dtype=int)] = True
    interface_nodes = np.zeros(len(end_v),dtype=bool)
    interface_nodes[reaction_nodes] = True
    assert np.all(fixed_nodes[reaction_nodes])
    power_by_node = np.sum(residual*stage_v,axis=1)
    energy['noninterface_constraint_power'] = float(np.sum(power_by_node[fixed_nodes & ~interface_nodes]))
    energy['free_momentum_residual_power'] = float(np.sum(power_by_node[~fixed_nodes]))
    energy['other_reaction_power'] = energy['noninterface_constraint_power']+energy['free_momentum_residual_power']
    energy['external_solid_work'] = 0.
    energy['fluid_balance_residual'] = (energy['new_fluid_kinetic']-energy['old_fluid_kinetic_mapped']
        +energy['backward_euler_dissipation']+dt*(energy['viscous_power']+energy['convection_power']
        +energy['pressure_power']-energy['body_force_power']-energy['traction_power']-energy['momentum_residual_power']))
    energy['balance_residual'] = (energy['new_fluid_kinetic']-energy['old_fluid_kinetic']
        +energy['new_solid']-energy['old_solid']+energy['backward_euler_dissipation']
        +dt*(energy['viscous_power']+energy['convection_power']+energy['pressure_power']
             -energy['body_force_power']-energy['traction_power']-energy['other_reaction_power'])
        -energy['mesh_transport']-energy['external_solid_work']+endpoint_work-structural_work)
    reported_energy = step['energy']
    energy_keys = {'old_fluid_kinetic','old_fluid_kinetic_mapped','new_fluid_kinetic','backward_euler_dissipation',
        'old_solid','new_solid','mesh_transport','external_solid_work','fluid_balance_residual','balance_residual'}
    energy_term_error = max(abs(v-reported_energy[k]) for k,v in energy.items() if k in energy_keys)
    power_term_error = max(abs(v-reported_energy[k]) for k,v in energy.items() if k not in energy_keys)
    return {
        'maximum_face_flux_error_m3_s':float(max_flux_error),
        'maximum_face_swept_error_m3':float(max_swept_error),
        'maximum_face_exchange_error_m3':float(max_exchange_error),
        'all_face_balance_m3':float(delta_volume+all_exchange),
        'port_balance_m3':float(delta_volume+port_exchange),
        'endpoint_port_balance_m3':float(delta_volume+endpoint_port_exchange),
        'reported_all_balance_error_m3':float(abs(delta_volume+all_exchange-step['relative_volume_balance_error_m3'])),
        'reported_port_balance_error_m3':float(abs(delta_volume+port_exchange-step['port_volume_balance_error_m3'])),
        'reported_endpoint_port_balance_error_m3':float(abs(delta_volume+endpoint_port_exchange-step['endpoint_port_volume_balance_error_m3'])),
        'solid_work_j':structural_work,
        'endpoint_work_j':endpoint_work,
        'reported_solid_work_error_j':float(abs(structural_work-step['structural_interface_work_j'])),
        'reported_endpoint_work_error_j':float(abs(endpoint_work-step['fluid_interface_work_j'])),
        'reported_temporal_mismatch_error_j':float(abs(endpoint_work-structural_work-step['temporal_interface_work_mismatch_j'])),
        'interface_force_error_n':force_error,
        'reaction_residual_error_n':reaction_residual_error,
        'selected_reaction_error_n':selected_reaction_error,
        'stage_velocity_error_m_s':float(np.max(abs(stage_v-((1-theta)*old_v+theta*end_v)))),
        'stage_pressure_error_pa':float(np.max(abs(np.asarray(step['stage_fluid_pressure'])-((1-theta)*np.asarray(step['old_fluid_pressure'])+theta*np.asarray(step['fluid_pressure']))))),
        'stage_reaction_history_error_n':float(np.max(abs(np.asarray(step['stage_momentum_residual'])-((1-theta)*np.asarray(step['old_momentum_residual'])+theta*np.asarray(step['momentum_residual']))))),
        'energy_term_error_j':float(energy_term_error),
        'power_term_error_w':float(power_term_error),
        'independent_energy_balance_j':float(energy['balance_residual']),
        'reported_energy_balance_error_j':float(abs(energy['balance_residual']-reported_energy['balance_residual'])),
        'backward_euler_dissipation_j':energy['backward_euler_dissipation'],
        'viscous_work_j':dt*energy['viscous_power'],
        'mesh_transport_j':energy['mesh_transport'],
        'port_work_j':dt*energy['traction_power'],
    }


def main():
    fixture = json.loads(Path(sys.argv[1]).read_text())
    assert fixture['schema']=='tetra-p2-fsi-refinement-v2'
    assert fixture['time_scheme'] in ('midpoint','backward-euler')
    assert fixture['duration_s']==0.04 and fixture['pressure_ramp_pa']==20.
    cases = fixture['cases']
    assert [c['steps'] for c in cases]==[2,4,8,16]
    checked = []
    for case in cases:
        result = case['result']
        assert len(result['steps'])==case['steps']
        audits = [audit_step(fixture,step,case['dt_s']) for step in result['steps']]
        aggregate = {
            'steps':case['steps'],
            'dt_s':case['dt_s'],
            'maximum_face_flux_error_m3_s':max(x['maximum_face_flux_error_m3_s'] for x in audits),
            'maximum_face_swept_error_m3':max(x['maximum_face_swept_error_m3'] for x in audits),
            'maximum_face_exchange_error_m3':max(x['maximum_face_exchange_error_m3'] for x in audits),
            'maximum_reported_ledger_error_m3':max(max(x['reported_all_balance_error_m3'],x['reported_port_balance_error_m3'],x['reported_endpoint_port_balance_error_m3']) for x in audits),
            'maximum_reported_work_error_j':max(max(x['reported_solid_work_error_j'],x['reported_endpoint_work_error_j'],x['reported_temporal_mismatch_error_j']) for x in audits),
            'maximum_interface_force_error_n':max(x['interface_force_error_n'] for x in audits),
            'maximum_reaction_residual_error_n':max(x['reaction_residual_error_n'] for x in audits),
            'maximum_selected_reaction_error_n':max(x['selected_reaction_error_n'] for x in audits),
            'maximum_stage_velocity_error_m_s':max(x['stage_velocity_error_m_s'] for x in audits),
            'maximum_stage_pressure_error_pa':max(x['stage_pressure_error_pa'] for x in audits),
            'maximum_stage_reaction_history_error_n':max(x['stage_reaction_history_error_n'] for x in audits),
            'maximum_independent_energy_term_error_j':max(x['energy_term_error_j'] for x in audits),
            'maximum_independent_power_term_error_w':max(x['power_term_error_w'] for x in audits),
            'maximum_independent_energy_balance_j':max(abs(x['independent_energy_balance_j']) for x in audits),
            'maximum_reported_energy_balance_error_j':max(x['reported_energy_balance_error_j'] for x in audits),
            'total_backward_euler_dissipation_j':sum(x['backward_euler_dissipation_j'] for x in audits),
            'total_viscous_work_j':sum(x['viscous_work_j'] for x in audits),
            'total_mesh_transport_j':sum(x['mesh_transport_j'] for x in audits),
            'total_port_work_j':sum(x['port_work_j'] for x in audits),
            'absolute_all_face_balance_m3':sum(abs(x['all_face_balance_m3']) for x in audits),
            'absolute_port_balance_m3':sum(abs(x['port_balance_m3']) for x in audits),
            'absolute_endpoint_port_balance_m3':sum(abs(x['endpoint_port_balance_m3']) for x in audits),
            'absolute_temporal_work_mismatch_j':sum(abs(x['endpoint_work_j']-x['solid_work_j']) for x in audits),
            'structural_interface_work_j':sum(x['solid_work_j'] for x in audits),
            'final_volume_change_m3':result['fluid_volume_m3']-fixture['initial_fluid_volume_m3'],
            'maximum_interface_velocity_mismatch_m_s':result['maximum_interface_velocity_mismatch_m_s'],
            'maximum_interface_power_mismatch_w':result['maximum_interface_power_mismatch_w'],
        }
        checked.append(aggregate)
    differences = {}
    for field in ('solid_displacement_m','fluid_velocity_m_s','fluid_pressure_pa'):
        values = [np.asarray(c['result'][field]) for c in cases]
        differences[field] = [float(np.max(abs(b-a))) for a,b in zip(values,values[1:])]
    dec = lambda values: all(b<a for a,b in zip(values,values[1:]))
    checks = {
        'independent_face_flux':all(c['maximum_face_flux_error_m3_s']<1e-12 for c in checked),
        'independent_face_sweep':all(c['maximum_face_swept_error_m3']<1e-12 for c in checked),
        'independent_exchange':all(c['maximum_face_exchange_error_m3']<1e-12 and c['maximum_reported_ledger_error_m3']<1e-12 for c in checked),
        'independent_interface_force_and_work':all(c['maximum_interface_force_error_n']<1e-10 and c['maximum_reported_work_error_j']<1e-14 for c in checked),
        'independent_momentum_reactions':all(c['maximum_reaction_residual_error_n']<1e-10 and c['maximum_selected_reaction_error_n']<1e-10 for c in checked),
        'stage_history':all(c['maximum_stage_velocity_error_m_s']<1e-12 and c['maximum_stage_pressure_error_pa']<1e-10 and c['maximum_stage_reaction_history_error_n']<1e-10 for c in checked),
        'independent_energy_terms':all(c['maximum_independent_energy_term_error_j']<1e-12 and c['maximum_independent_power_term_error_w']<1e-10 and c['maximum_reported_energy_balance_error_j']<1e-12 for c in checked),
        'discrete_coupled_energy_balance':all(c['maximum_independent_energy_balance_j']<1e-12 for c in checked),
        'fluid_energy_terms':all((c['total_backward_euler_dissipation_j']==0 if fixture['time_scheme']=='midpoint' else c['total_backward_euler_dissipation_j']>0) and c['total_viscous_work_j']>0 and abs(c['total_port_work_j'])>1e-8 for c in checked),
        'all_face_balance':all(c['absolute_all_face_balance_m3']<1e-12 for c in checked),
        'interface_matching':all(c['maximum_interface_velocity_mismatch_m_s']<1e-9 and c['maximum_interface_power_mismatch_w']<1e-14 for c in checked),
        'state_differences_decrease':all(dec(v) for v in differences.values()),
        'port_balance_refines':dec([c['absolute_port_balance_m3'] for c in checked]),
        'endpoint_port_balance_refines':dec([c['absolute_endpoint_port_balance_m3'] for c in checked]),
        'trapezoid_improves_port_balance':all(c['absolute_port_balance_m3']<c['absolute_endpoint_port_balance_m3'] for c in checked),
        'temporal_interface_work_behavior':(all(c['absolute_temporal_work_mismatch_j']<1e-10 for c in checked)
            if fixture['time_scheme']=='midpoint' else dec([c['absolute_temporal_work_mismatch_j'] for c in checked])),
    }
    checks = {k:bool(v) for k,v in checks.items()}
    output = {'schema':'tetra-p2-fsi-refinement-audit-v2','time_scheme':fixture['time_scheme'],'status':'passed' if all(checks.values()) else 'failed',
              'checks':checks,'cases':checked,'successive_max_differences':differences,
              'limitations':'One synthetic cube, one smooth pressure ramp, Stokes flow, and four time resolutions; the discrete balance includes mesh transport and residual interface mismatch; no analytic accuracy reference, continuum energy-conservation proof, anatomy, or clinical validation.'}
    with Path(sys.argv[2]).open('x') as stream:
        json.dump(output,stream,indent=2,allow_nan=False)
        stream.write('\n')
    print(json.dumps(output),flush=True)
    return 0 if all(checks.values()) else 1


if __name__=='__main__':
    raise SystemExit(main())
