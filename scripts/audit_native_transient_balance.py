#!/usr/bin/env python3
"""Independent finite-strain generalized-alpha force and Newmark audit.

Supports saved strides one and two. For stride two, reconstruct the intermediate
acceleration from both saved velocities, then independently check displacement
kinematics. Uses no native or Heart force/mass assembly.
"""
import argparse
import json
from pathlib import Path
import numpy as np
from audit_native_solid_patch import load, sha, source_mesh
from audit_native_passive_solid import geometry, exterior, boundaries, response
from vtk_inline_reference import InlineVtk
from native_active_fiber_reference import binding_audit, active_piola, coefficient


def forces(points,cells,gradients,volumes,fixed,loads,u,acceleration,case,factor,active_fibers=None,active_tension=0.):
    f=np.eye(3)+np.einsum('eai,eaj->eij',u[cells],gradients)
    piola,_,jacobian=response(f,case['young_modulus_pa'],case['poisson_ratio'])
    if active_fibers is not None:piola+=active_piola(f,active_fibers,active_tension)
    internal=np.zeros_like(points)
    nodal=volumes[:,None,None]*np.einsum('eij,eaj->eai',piola,gradients)
    np.add.at(internal,cells.ravel(),nodal.reshape(-1,3))
    ac=acceleration[cells]
    nodal=case['dynamics']['density_kg_m3']*volumes[:,None,None]/20*(ac+ac.sum(1)[:,None,:])
    inertia=np.zeros_like(points);np.add.at(inertia,cells.ravel(),nodal.reshape(-1,3))
    external=np.zeros_like(points);current=points+u
    for faces,orientation,pressure in loads:
        xyz=current[faces]
        area=np.cross(xyz[:,1]-xyz[:,0],xyz[:,2]-xyz[:,0])/2*orientation[:,None]
        np.add.at(external,faces.ravel(),np.repeat(-pressure*factor*area/3,3,axis=0))
    residual=internal+inertia-external
    reactions=np.where(fixed,residual,0.)
    return {'free_residual_l2_n':float(np.linalg.norm(residual[~fixed])),
            'reaction_momentum_error_n':float(np.linalg.norm(reactions.sum(0)+external.sum(0)-inertia.sum(0))),
            'force_scale_n':float(np.linalg.norm(external)+np.linalg.norm(inertia)),
            'minimum_stage_relative_jacobian':float(jacobian.min())}


def audit(run,protocol):
    assert protocol['schema']=='heart-native-transient-balance-protocol-v1'
    case=load(run/'case.json',maximum_bytes=100_000_000);record=load(run/'execution.json')
    assert case['schema'] in ('heart-native-transient-neo-hookean-solid-case-v1','heart-native-active-transient-solid-case-v1') and record['status']=='completed_unvalidated'
    assert record['nonlinear_stopping']['status']=='converged'
    assert sha((run/'case.json').read_bytes())==record['case_sha256']
    raw=(run/'source.vtu').read_bytes();assert sha(raw)==record['source_mesh_sha256'];points,cells=source_mesh(raw)
    dynamics=case['dynamics'];stride=dynamics['output_interval_steps'];dt=dynamics['time_step_seconds']
    assert stride in protocol['supported_output_intervals']
    assert record['time_integration']['native_pressure_clock_delay_seconds']==dt/3
    assert record['time_integration']['initial_state'].startswith('zero displacement')
    active_fibers=binding_audit(run,case,record,points,cells) if case.get('active_fiber_stress') is not None else None
    gradients,volumes=geometry(points,cells);fixed,loads=boundaries(points,cells,case,exterior(points,cells),allow_unloaded=active_fibers is not None)
    expected=cells.copy();dm=np.transpose(points[cells[:,1:]]-points[cells[:,:1]],(0,2,1));positive=np.linalg.det(dm)>0;expected[positive]=expected[positive][:,[1,0,2,3]]
    states={0:[np.zeros_like(points) for _ in range(3)]}
    steps=list(range(stride,dynamics['number_of_steps']+1,stride));assert len(steps)==len(record['results'])
    for step,item in zip(steps,record['results']):
        name=f'native/1-procs/result_{step:03}.vtu';assert item['file']==name
        raw=(run/name).read_bytes();assert sha(raw)==item['sha256'] and len(raw)==item['bytes'];rd=InlineVtk(raw)
        xyz=rd.array('Points');assert np.array_equal(xyz,points) or np.array_equal(xyz,points.astype(np.float32).astype(float))
        assert np.array_equal(rd.array('Cells','connectivity').reshape(-1,4),expected)
        assert np.array_equal(rd.array('Cells','offsets'),np.arange(1,len(cells)+1)*4) and np.all(rd.array('Cells','types')==10)
        node=[n for n in rd.root.findall('./UnstructuredGrid/FieldData/DataArray') if n.get('Name')=='TimeValue'];assert len(node)==1
        time=float(rd.array_node(node[0])[0]);assert abs(time-step*dt)<=8*np.finfo(float).eps*step*max(step*dt,dt)
        states[step]=[rd.array('PointData',name) for name in ['Displacement','Velocity','Acceleration']]
        assert all(a.shape==points.shape and np.isfinite(a).all() for a in states[step])
    integration=protocol['integration'];beta=integration['beta'];gamma=integration['gamma'];af=integration['alpha_f'];am=integration['alpha_m']
    if stride==2:
        for step in steps:
            u0,v0,a0=states[step-2];_,v2,a2=states[step]
            a1=(v2-v0)/dt-(1-gamma)*a0-gamma*a2
            u1=u0+dt*v0+dt*dt*((.5-beta)*a0+beta*a1)
            v1=v0+dt*((1-gamma)*a0+gamma*a1)
            states[step-1]=[u1,v1,a1]
    gates=protocol['gates'];results=[]
    for step in range(1,dynamics['number_of_steps']+1):
        u0,v0,a0=states[step-1];u1,v1,a1=states[step]
        predicted_u=u0+dt*v0+dt*dt*((.5-beta)*a0+beta*a1)
        predicted_v=v0+dt*((1-gamma)*a0+gamma*a1)
        ue=float(np.linalg.norm(predicted_u-u1));ve=float(np.linalg.norm(predicted_v-v1))
        ustage=(1-af)*u0+af*u1;astage=(1-am)*a0+am*a1
        stage_time=(step-1+af)*dt;factor=min(stage_time/dynamics['pressure_ramp_seconds'],1.)
        tension=coefficient(case,stage_time) if active_fibers is not None else 0.
        values=forces(points,cells,gradients,volumes,fixed,loads,ustage,astage,case,factor,active_fibers,tension)
        if active_fibers is not None:values['active_force_stage_second_piola_coefficient_pa']=tension
        endf=np.eye(3)+np.einsum('eai,eaj->eij',u1[cells],gradients);end_j=float(np.linalg.det(endf).min())
        checks={'free_force_balance':values['free_residual_l2_n']<=gates['force_absolute_n']+gates['force_relative_l2']*values['force_scale_n'],
                'reaction_momentum_balance':values['reaction_momentum_error_n']<=gates['force_absolute_n']+gates['force_relative_l2']*values['force_scale_n'],
                'displacement_kinematics':ue<=gates['kinematic_displacement_absolute_m']+gates['kinematic_relative_l2']*float(np.linalg.norm(u1)),
                'velocity_kinematics':ve<=gates['kinematic_velocity_absolute_m_s']+gates['kinematic_relative_l2']*float(np.linalg.norm(v1)),
                'constraints':float(np.abs(u1[fixed]).max())<=gates['maximum_constraint_displacement_m'],
                'positive_stage_and_end_jacobians':min(end_j,values['minimum_stage_relative_jacobian'])>gates['minimum_deformed_relative_jacobian']}
        values.update(displacement_kinematic_l2_m=ue,velocity_kinematic_l2_m_s=ve,minimum_end_relative_jacobian=end_j)
        assert np.isfinite(list(values.values())).all()
        results.append({'step':step,'saved':step%stride==0,'time_seconds':step*dt,'force_stage_time_seconds':stage_time,'values':values,'checks':checks,'passed':all(checks.values())})
    return {'schema':'heart-native-transient-balance-audit-v1','scope':protocol['scope'],'passed':all(x['passed'] for x in results),'steps':results,'vertices':len(points),'tetrahedra':len(cells),'saved_stride':stride,'intermediate_states_reconstructed':stride==2,'active_fiber_binding_verified':active_fibers is not None,'execution_sha256':sha((run/'execution.json').read_bytes()),'auditor_sha256':sha(Path(__file__).read_bytes())}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['run','protocol','output']:p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();result=audit(a.run,load(a.protocol));result['protocol_sha256']=sha(a.protocol.read_bytes())
    with a.output.open('x') as stream:json.dump(result,stream,indent=2,allow_nan=False);stream.write('\n')
    print(json.dumps({'passed':result['passed'],'steps':len(result['steps'])}));raise SystemExit(0 if result['passed'] else 1)


if __name__=='__main__':main()
