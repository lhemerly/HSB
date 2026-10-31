#!/usr/bin/env python3
"""Independent finite-strain solid and fluid reconstruction of an objective FSI activation trace."""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np
from audit_objective_circulation import surface, sweep
from audit_tetra_p2_duct import edge_map
from audit_tetra_p2_reaction import integrate


def volume(x,cells):
    v=x[cells];return float(np.sum(np.abs(np.linalg.det(v[:,1:,:]-v[:,0:1,:])))/6)


def main():
    if len(sys.argv)!=3:raise SystemExit('usage: audit_hyperelastic_objective_active_cycle.py TRACE_JSON OUTPUT_JSON')
    path=Path(sys.argv[1]);raw=path.read_bytes()
    if path.name.endswith('.partial.jsonl'):
        events=[json.loads(line) for line in raw.splitlines()]
        assert len(events)>=2 and events[0]['event']=='initial' and events[-1]['event'] in ('failed','completed')
        assert all(event['event']=='accepted' for event in events[1:-1])
        d=events[0]['data'];d['observations']=[event['data'] for event in events[1:-1]]
        status=events[-1]['event'];failure=events[-1].get('error')
    else:
        d=json.loads(raw);status='completed';failure=None
    rows=d['observations'];n=d['steps']
    assert d['schema'] in ('hyperelastic-objective-active-synthetic-v1','active-matching-cycle-synthetic-v1') and 0<len(rows)<=n
    active=d['schema']=='active-matching-cycle-synthetic-v1'
    assert (status=='completed' and len(rows)==n) or (status=='failed' and len(rows)<n)
    period=d['period_s']; dt=period/n; fluid_cells=np.asarray(d['fluid_cells'],dtype=int)
    solid_cells=np.asarray(d['solid_cells'],dtype=int);xs=np.asarray(d['solid_reference']);masses=np.asarray(d['solid_mass_kg'])
    if active:
        fibers=np.asarray(d['reference_fibers']);assert fibers.shape==(len(solid_cells),3)
        assert np.max(np.abs(np.sum(fibers*fibers,axis=1)-1))<1e-12
        assert np.max(np.abs(np.asarray(d['initial_tension_pa'])))==0
        old_active_force=np.zeros_like(xs)
        assert np.max(np.abs(np.asarray(d['initial_active_force'])))<1e-20
    fixed=np.zeros_like(xs,dtype=bool)
    for i,k in d['solid_fixed_dofs']:fixed[i,k]=True
    young=d['solid_young_pa'];poisson=d['solid_poisson'];mu=young/(2*(1+poisson));bulk=young/(3*(1-2*poisson))
    groups=d['port_face_groups']; nodes={int(k):np.asarray(v,dtype=int) for k,v in d['face_nodes']}
    cell_nodes=np.asarray(d['fluid_cell_nodes'],dtype=int);edges=edge_map(fluid_cells,cell_nodes)
    old_x=np.asarray(d['initial_fluid_vertices']);old_v=np.asarray(d['initial_fluid_velocity']);old_faces=d['initial_boundary_faces']
    old_u=np.asarray(d['initial_solid_displacement']);old_sv=np.asarray(d['initial_solid_velocity']);old_a=np.asarray(d['initial_solid_acceleration'])
    initial_fluid=volume(old_x,fluid_cells);assert abs(initial_fluid-d['initial_fluid_volume_m3'])<1e-20
    initial_total=initial_fluid+d['initial_circuit_volume_m3'];results=[]
    for i,row in enumerate(rows):
        t=(i+1)*dt;assert abs(row['time_s']-t)<1e-13 and abs(row['dt_s']-dt)<1e-15
        x=np.asarray(row['fluid_vertices']);v=np.asarray(row['fluid_velocity']);face=row['boundary_faces'];w0=np.asarray(row['initial_mesh_velocity']);w1=np.asarray(row['endpoint_mesh_velocity'])
        ex=row['boundary_exchange'];port_vol=[];source0=[];source1=[];max_flux=0.;max_sweep=0.
        for group in groups:
            vtotal=0.;change=0.
            for face_id in group:
                oldids,oldarea,oldnormal=surface(old_x,old_faces[face_id]);ids,area,normal=surface(x,face[face_id]);assert np.array_equal(oldids,ids)
                q0=float(oldarea*np.dot(old_v[nodes[face_id][3:]].mean(axis=0),oldnormal));q1=float(area*np.dot(v[nodes[face_id][3:]].mean(axis=0),normal))
                mq0=float(oldarea*np.dot(w0[ids].mean(axis=0),oldnormal));mq1=float(area*np.dot(w1[ids].mean(axis=0),normal))
                swept=sweep(old_x,x,w0,ids,dt);measure=ex[face_id];assert measure['face']==face_id
                max_flux=max(max_flux,abs(q0-measure['initial_fluid_flux_m3_s']),abs(q1-measure['endpoint_fluid_flux_m3_s']))
                max_sweep=max(max_sweep,abs(swept-measure['swept_mesh_volume_m3']))
                rel=dt*(q0+q1)/2-swept;assert abs(rel-measure['relative_volume_m3'])<1e-20
                vtotal+=rel;change+=(q1-mq1)-(q0-mq0)
            port_vol.append(vtotal);source0.append(vtotal/dt-change/2);source1.append(vtotal/dt+change/2)
        assert max_flux<1e-18 and max_sweep<1e-20
        assert np.max(np.abs(np.asarray(port_vol)-row['port_volumes_m3']))<1e-20
        assert np.max(np.abs(np.asarray(source0)-row['source_start_m3_s']))<1e-17
        assert np.max(np.abs(np.asarray(source1)-row['source_end_m3_s']))<1e-17
        w=np.full_like(v,np.nan);w[:len(x)]=w1
        for (a,b),node in edges.items():w[node]=(w1[a]+w1[b])/2
        assert np.isfinite(w).all()
        pressure=np.asarray(row['stage_pressure']);tractions=[]
        for port,group in enumerate(groups):
            tractions.extend([-row['port_pressures_pa'][port]*np.asarray(face[j]['normal']) for j in group])
        data={'vertices':x,'cells':fluid_cells,'cell_nodes':cell_nodes,'velocity':v,'initial_velocity':old_v,
              'mesh_velocity':w,'body_force':np.zeros_like(v),'pressure':pressure,'rho':d['rho'],'mu':d['mu'],
              'dt':dt,'boundary_faces':face,'traction_faces':d['traction_faces'],'traction':tractions}
        momentum,_=integrate(data,8,mode='stokes');coarse,_=integrate(data,6,mode='stokes')
        momentum_error=float(np.max(np.abs(momentum-np.asarray(row['stage_momentum_residual']))))
        quadrature_error=float(np.max(np.abs(momentum-coarse)));assert momentum_error<1e-12 and quadrature_error<1e-12
        u=np.asarray(row['solid_displacement']);sv=np.asarray(row['solid_velocity']);a=np.asarray(row['solid_acceleration']);force=np.asarray(row['solid_force'])
        internal=np.zeros_like(u);active_force=np.zeros_like(u)
        for cell_index,cell in enumerate(solid_cells):
            points=xs[cell];grads=np.linalg.inv(np.column_stack((np.ones(4),points)))[1:,:].T
            vol=abs(float(np.linalg.det((points[1:]-points[0]).T)))/6
            deformation=np.eye(3)+u[cell].T@grads;jacobian=float(np.linalg.det(deformation))
            if not math.isfinite(jacobian) or jacobian<=0:raise ValueError('invalid finite-strain Jacobian')
            inverse_transpose=np.linalg.inv(deformation).T;invariant=float(np.sum(deformation*deformation))
            stress=mu*jacobian**(-2/3)*(deformation-invariant*inverse_transpose/3)+bulk*(jacobian-1)*inverse_transpose
            if active:
                tension=row['solid_tension_pa'][cell_index]
                expected=d['peak_active_tension_pa']*math.sin(math.pi*(i+1)/n)**2
                assert math.isfinite(tension) and abs(tension-expected)<1e-14
                active_stress=tension*np.outer(deformation@fibers[cell_index],fibers[cell_index])
                for j,node in enumerate(cell):active_force[node]+=vol*(active_stress@grads[j])
                stress=stress+active_stress
            for j,node in enumerate(cell):internal[node]+=vol*(stress@grads[j])
        residual=float(np.max(np.abs((masses[:,None]*a+internal-force)[~fixed])))
        u_error=float(np.max(np.abs(u-(old_u+dt*old_sv+0.25*dt*dt*(old_a+a)))))
        v_error=float(np.max(np.abs(sv-(old_sv+0.5*dt*(old_a+a)))))
        assert residual<1e-9 and u_error<1e-16 and v_error<1e-12
        if active:
            active_force_error=float(np.max(np.abs(active_force-np.asarray(row['solid_active_force']))))
            active_work=-0.5*float(np.sum((old_active_force+active_force)*(u-old_u)))
            recorded_work=row['fsi_diagnostics']['energy']['active_solid_work_j']
            work_error=abs(active_work-recorded_work)
            assert active_force_error<1e-14 and work_error < 1e-24+1e-12*max(abs(active_work),abs(recorded_work))
            old_active_force=active_force
        vols=np.asarray(row['compartment_volumes_m3']); phase=(t/period)%1.; activation=math.sin(math.pi*phase/0.5)**2 if phase<0.5 else 0.
        pp=[(1e8+2e8*activation)*(vols[0]-1e-9),(vols[1]-1e-9)/1e-8]
        assert np.max(np.abs(np.asarray(pp)-row['compartment_pressures_pa']))<1e-12
        assert np.max(np.abs(np.asarray(pp)-row['port_pressures_pa']))<=1.01e-7
        vessel=sum(c[0] for c in row['vessel_cells'])*d['vessel']['length_m']/d['vessel']['cells']
        circuit=sum(vols)+vessel;assert abs(circuit-row['circulation_volume_m3'])<1e-20
        total=volume(x,fluid_cells)+circuit-initial_total
        assert abs(total-row['cumulative_volume_change_m3'])<1e-18 and abs(total)<1e-18
        results.append({'time_s':t,'volume_error_m3':total,'pressure_pa':pp,'momentum_error_n':momentum_error,
            'quadrature_error_n':quadrature_error,'solid_residual_n':residual,'newmark_displacement_error_m':u_error,
            'newmark_velocity_error_m_s':v_error,'flux_error_m3_s':max_flux,'swept_volume_error_m3':max_sweep,
            **({'active_force_error_n':active_force_error,'active_work_j':active_work,'active_work_error_j':work_error} if active else {})})
        old_x=x;old_v=v;old_faces=face;old_u=u;old_sv=sv;old_a=a
    result={'trace_sha256':hashlib.sha256(raw).hexdigest(),'numpy_version':np.__version__,'steps':n,'period_s':period,
        'status':status,'failure':failure,'accepted_steps':len(rows),'states':results,'scope':'Synthetic accelerated activation, independent 3D momentum, finite-strain solid including any prescribed active stress, port, pressure and volume checks; no independent 1D time integration, anatomical or clinical validation.'}
    with Path(sys.argv[2]).open('x') as out:out.write(json.dumps(result,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print('independent finite-strain objective active-cycle audit passed')


if __name__=='__main__':main()
