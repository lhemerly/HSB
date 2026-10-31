#!/usr/bin/env python3
"""Independently audit a synthetic cardiac-circuit/FSi startup fixture."""
import json
import math
import sys
from pathlib import Path
import numpy as np
from audit_tetra_p2_reaction import integrate
from audit_tetra_p2_duct import edge_map,face_rule
from audit_tetra_oseen_volume import quadrature
from audit_tetra_p2 import basis


def initial_audit(d):
    mode='nonlinear' if d.get('steady_navier_stokes_initialization') is not None else 'stokes'
    low,_=integrate(d,6,mode=mode); actual,balance=integrate(d,8,mode=mode)
    reported=np.asarray(d['momentum_residual_n']); xyz=np.asarray(d['vertices']); solid_xyz=np.asarray(d['solid_vertices'])+np.asarray(d['initial_solid_displacement_m'])
    face=d['boundary_faces']; solid_faces=d['solid_boundary_faces']; edges=edge_map(np.asarray(d['cells']),np.asarray(d['cell_nodes']))
    rows={}; pairs={}
    for m in d['interface_mapping']:
        fv=face[m['fluid_face']]['vertices']; sv=solid_faces[m['structural_face']]
        for vertex,weights in zip(fv,m['weights']):
            weights=np.asarray(weights); coords=weights@solid_xyz[sv]
            if np.max(np.abs(coords-xyz[vertex]))>1e-12 or abs(weights.sum()-1)>1e-12:raise ValueError('interface map mismatch')
            row={int(i):float(w) for i,w in zip(sv,weights) if abs(w)>1e-15}
            if vertex in rows and any(abs(row.get(i,0)-rows[vertex].get(i,0))>1e-12 for i in set(row)|set(rows[vertex])):
                raise ValueError('inconsistent interface row')
            rows[vertex]=row
        for i,j in ((0,1),(0,2),(1,2)):
            pair=tuple(sorted((int(fv[i]),int(fv[j])))); node=edges[pair]
            if node in pairs and pairs[node]!=pair:raise ValueError('inconsistent P2 edge')
            pairs[node]=pair
    vertex_force={v:-actual[v].copy() for v in rows}
    for node,(a,b) in pairs.items():
        vertex_force[a]-=0.5*actual[node];vertex_force[b]-=0.5*actual[node]
    solid=np.zeros((len(solid_xyz),3))
    for v,force in vertex_force.items():
        for target,w in rows[v].items():solid[target]+=w*force
    nodes=sorted(set(rows)|set(pairs))
    if nodes!=d['interface_nodes']:raise ValueError('interface node ownership mismatch')
    interface_error=float(np.max(np.abs(-actual[nodes]-np.asarray(d['interface_force_n']))))
    solid_error=float(np.max(np.abs(solid-np.asarray(d['solid_force_n']))))
    metrics={'maximum_momentum_residual_error_n':float(np.max(np.abs(actual-reported))),
        'maximum_free_residual_n':float(np.max(np.abs(np.delete(actual,d['boundary_nodes'],axis=0)))),
        'maximum_interface_force_error_n':interface_error,'maximum_structural_force_error_n':solid_error,
        'maximum_reaction_n':float(np.max(np.abs(actual))), 'quadrature_difference_n':float(np.max(np.abs(actual-low))),
        'global_balance_error_n':float(np.max(np.abs(actual.sum(axis=0)-balance)))}
    if metrics['maximum_reaction_n']<1e-6 or max(metrics[k] for k in metrics if k!='maximum_reaction_n')>1e-12:
        raise ValueError('initial fluid/structure load audit failed')
    return metrics


def flat(x):
    a=np.asarray(x,dtype=float).reshape(-1)
    if not a.size or not np.isfinite(a).all():raise ValueError('invalid numerical output')
    return a


def port_geometry_audit(d, ports):
    xyz=np.asarray(d['vertices']); cells=np.asarray(d['cells']); pressure=np.asarray(d['pressure'])
    reference=np.asarray(d.get('reference_vertices',d['vertices']))
    faces=d['boundary_faces']; traction=np.asarray(d['traction']); selected=d['traction_faces']
    groups=[[],[]]; errors=[]; trace_errors=[]
    offsets=d.get('traction_offsets_pa')
    for j,(face_id,force) in enumerate(zip(selected,traction)):
        face=faces[face_id]; vertices=face['vertices']; coords=reference[vertices]
        if np.max(np.abs(coords[:,0]))<1e-12:group=0
        elif np.max(np.abs(coords[:,0]-0.001))<1e-12:group=1
        else:raise ValueError('traction face outside port planes')
        groups[group].append(face_id); p=d['circuit_pressure_pa'][ports[group]]
        trace_errors.extend(np.abs(pressure[vertices]-p))
        if d.get('steady_stokes_initialization') is None and d.get('steady_navier_stokes_initialization') is None:errors.extend(np.abs(pressure[vertices]-p))
        if offsets is None:
            errors.extend(np.abs(force+p*np.asarray(face['normal'])))
        else:
            errors.extend(np.abs(force-np.asarray(offsets[j])+p*np.asarray(face['normal'])).reshape(-1))
    if list(map(len,groups))!=[8,8] or len(set(selected))!=16 or max(errors)>1e-9:
        raise ValueError('initial port pressure or traction mismatch')
    volume=sum(abs(np.linalg.det((xyz[cell[1:]]-xyz[cell[0]]).T))/6 for cell in cells)
    if d.get('hydrostatic_equilibrium_iterations') is None and d.get('steady_fsi_initialization_iterations') is None and abs(volume-1e-9)>1e-20:raise ValueError('unexpected initial fluid volume')
    if volume<=0:raise ValueError('invalid fluid volume')
    return {'faces_per_port':list(map(len,groups)), 'maximum_pressure_or_traction_error_pa':float(max(errors)),
            'maximum_port_pressure_trace_difference_pa':float(max(trace_errors)),
            'initial_fluid_volume_m3':float(volume)}


def initial_flow_audit(d,order):
    xyz=np.asarray(d['vertices']); reference=np.asarray(d['reference_vertices']); velocity=np.asarray(d['velocity'])
    edges=edge_map(np.asarray(d['cells']),np.asarray(d['cell_nodes']));shape,weights=face_rule(order);q=[0.,0.]
    for face_id in d['traction_faces']:
        face=d['boundary_faces'][face_id];v=face['vertices'];coords=reference[v]
        if np.max(np.abs(coords[:,0]))<1e-12:group=0
        elif np.max(np.abs(coords[:,0]-0.001))<1e-12:group=1
        else:raise ValueError('flow face outside port planes')
        nodes=[*v,*[edges[tuple(sorted((int(v[a]),int(v[b]))))] for a,b in ((0,1),(0,2),(1,2))]]
        q[group]+=float(face['area']*np.dot(weights,(shape@velocity[nodes])@np.asarray(face['normal'])))
    return q


def initial_continuity_audit(d,order):
    xyz=np.asarray(d['vertices']);cells=np.asarray(d['cells']);nodes=np.asarray(d['cell_nodes']);u=np.asarray(d['velocity'])
    lam,w=quadrature(order);weak=np.zeros(len(xyz));divergence_l2=0.
    for cell,local in zip(cells,nodes):
        matrix=np.column_stack((np.ones(4),xyz[cell]));volume=abs(np.linalg.det(matrix))/6
        gradients=np.linalg.inv(matrix)[1:,:].T;_,grad=basis(lam,gradients)
        grad_u=np.einsum('ik,qij->qkj',u[local],grad);div=np.trace(grad_u,axis1=1,axis2=2)
        weak[cell]+=lam.T@(w*volume*div);divergence_l2+=float(np.dot(w,div*div)*volume)
    return {'maximum_weak_divergence_m3_s':float(np.max(np.abs(weak))),'divergence_l2_m3_s2':float(divergence_l2)}


def network_volume(segments):
    total=0.
    for segment in segments:
        areas=segment['cell_areas_m2'];length=segment['length_m']
        if not areas or not math.isfinite(length) or length<=0 or not all(math.isfinite(a) and a>0 for a in areas):raise ValueError('invalid network storage')
        total+=math.fsum(areas)*length/len(areas)
    return total


def initial_volume_balance_audit(d,geometry,final,last,cumulative_tolerance):
    meta=d['initial_volume_balance'];before=np.asarray(meta['prebalance_circuit_volumes_m3']);after=np.asarray(d['circuit_volumes_m3'])
    reference=np.asarray(d['reference_circuit_volumes_m3']);donor=meta['donor_compartment'];protected=meta['protected_compartments']
    if donor!=2 or protected!=[5,6] or len(before)!=8 or len(after)!=8 or len(reference)!=8:raise ValueError('unexpected initial volume allocation')
    initial_segments=meta['network_segments'];final_segments=final['network_segments']
    if len(initial_segments)!=len(final_segments) or any(a['length_m']!=b['length_m'] or len(a['cell_areas_m2'])!=len(b['cell_areas_m2']) for a,b in zip(initial_segments,final_segments)):
        raise ValueError('network topology changed')
    network=network_volume(initial_segments);final_network=network_volume(final_segments)
    actual_external=geometry['initial_fluid_volume_m3']
    reference_total=math.fsum([*reference,network]);combined=math.fsum([*after,network,actual_external])
    tolerance=meta['tolerance_m3']
    if abs(meta['target_total_m3']-reference_total)>tolerance or abs(meta['external_volume_m3']-actual_external)>1e-20:
        raise ValueError('volume target or external volume mismatch')
    if abs(combined-reference_total)>tolerance or abs(meta['combined_residual_m3'])>tolerance:
        raise ValueError('combined initial volume mismatch')
    if np.max(np.abs(np.delete(after-before,donor)))!=0 or abs((after[donor]-before[donor])-meta['compartment_adjustment_m3'])>1e-22:
        raise ValueError('unexpected donor adjustment')
    if any(d['circuit_pressure_pa'][i]!=meta['prebalance_circuit_pressures_pa'][i] for i in protected):
        raise ValueError('protected port pressure changed')
    final_xyz=np.asarray(final['fluid_vertices_m']);cells=np.asarray(d['cells'])
    final_external=math.fsum(abs(np.linalg.det((final_xyz[cell[1:]]-final_xyz[cell[0]]).T))/6 for cell in cells)
    final_circuit=np.asarray(final['circuit_volumes_m3'])
    if final_xyz.shape!=np.asarray(d['vertices']).shape or len(final_circuit)!=8 or not np.isfinite(final_xyz).all() or final_external<=0:
        raise ValueError('invalid final volume data')
    initial_delta=math.fsum([*(float(a-b) for a,b in zip(after,reference)),actual_external])
    final_delta=math.fsum([*(float(a-b) for a,b in zip(final_circuit,reference)),final_network-network,final_external])
    if abs(initial_delta)>tolerance or abs(final_delta)>cumulative_tolerance+tolerance:
        raise ValueError('independent total volume check failed')
    if abs((final_delta-initial_delta)-last['cumulative_volume_change_m3'])>tolerance:
        raise ValueError('reported total-volume change mismatch')
    return {'reference_total_m3':reference_total,'combined_total_m3':combined,'difference_m3':combined-reference_total,
            'network_volume_m3':network,'external_volume_m3':actual_external,'donor_adjustment_m3':float(after[donor]-before[donor]),
            'independent_initial_difference_m3':initial_delta,'independent_final_difference_m3':final_delta,
            'reported_cumulative_volume_change_m3':last['cumulative_volume_change_m3'],'final_fluid_volume_m3':final_external,
            'final_network_volume_m3':final_network}


def solid_equilibrium_audit(d):
    xyz=np.asarray(d['solid_vertices']); cells=np.asarray(d['solid_cells']); u=np.asarray(d['initial_solid_displacement_m'])
    force=np.zeros_like(u);mass=np.zeros(len(xyz));mat=d['solid_material'];e=mat['young_modulus_pa'];nu=mat['poisson_ratio']
    mu=e/(2*(1+nu));lam=e*nu/((1+nu)*(1-2*nu))
    for cell in cells:
        matrix=np.column_stack((np.ones(4),xyz[cell]));volume=abs(np.linalg.det(matrix))/6
        grad=np.linalg.inv(matrix)[1:,:].T; gu=u[cell].T@grad; strain=(gu+gu.T)/2
        stress=2*mu*strain+lam*np.trace(strain)*np.eye(3)
        force[cell]+=volume*(grad@stress.T);mass[cell]+=d['rho']*volume/4
    expected=np.asarray(d['solid_force_n']);free=np.ones_like(u,dtype=bool)
    for vertex,axis in d['solid_fixed_dofs']:free[vertex,axis]=False
    if np.max(np.abs(u[~free]))!=0 or not free.any():raise ValueError('invalid solid constraints')
    residual=expected-force;accel=np.zeros_like(u);accel[free]=(residual/mass[:,None])[free]
    actual=np.asarray(d['initial_solid_acceleration_m_s2'])
    metrics={'maximum_free_force_residual_n':float(np.max(np.abs(residual[free]))),
             'maximum_initial_acceleration_m_s2':float(np.max(np.abs(actual))),
             'maximum_acceleration_reconstruction_error_m_s2':float(np.max(np.abs(accel-actual))),
             'maximum_displacement_m':float(np.max(np.abs(u))),
             'iterations':d.get('steady_fsi_initialization_iterations') or d['hydrostatic_equilibrium_iterations']}
    if metrics['maximum_displacement_m']<1e-10 or metrics['maximum_free_force_residual_n']>1e-15 or metrics['maximum_initial_acceleration_m_s2']>1e-6 or metrics['maximum_acceleration_reconstruction_error_m_s2']>1e-7:
        raise ValueError('solid hydrostatic equilibrium failed')
    return metrics


def topology_audit(topology):
    mode=topology['mode']; original=topology['original_0d_connections']; active=topology['active_0d_connections']
    ports=topology['three_dimensional_compartments']
    if mode in ('replacement','replacement-rest','replacement-equilibrium','replacement-flow','replacement-nonlinear','replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded','bridge'):
        if ports!=[5,6] or topology['zero_dimensional_components']!=2:raise ValueError('wrong replacement endpoints')
        remaining=list(original)
        matches=[i for i,p in enumerate(remaining) if set(p)==set(ports)]
        if len(matches)!=1:raise ValueError('ambiguous original connection')
        remaining.pop(matches[0])
        if remaining!=active or any(set(p)==set(ports) for p in active):raise ValueError('replacement left a duplicate 0D path')
        if mode=='bridge' and (topology['declared_external_links']!=[[5,6]] or not topology['standalone_advance_rejected']):
            raise ValueError('external bridge declaration missing')
        if mode in ('replacement','replacement-rest','replacement-equilibrium','replacement-flow','replacement-nonlinear','replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded') and topology['declared_external_links']:raise ValueError('unexpected pending link')
    elif mode == 'parallel':
        if ports!=[0,1] or original!=active or topology['zero_dimensional_components']!=1:raise ValueError('wrong parallel topology')
    else:raise ValueError('unknown topology')
    graph={('c',i):set() for i in range(8)}
    def edge(a,b):
        graph.setdefault(a,set()).add(b);graph.setdefault(b,set()).add(a)
    for a,b in active:edge(('c',a),('c',b))
    for segment in topology['one_dimensional_segments']:
        if not segment['open']:raise ValueError('closed network segment')
        edge(('n',segment['start_node']),('n',segment['end_node']))
    for binding in topology['one_dimensional_bindings']:
        edge(('n',binding['network_node']),('c',binding['compartment']))
    def components():
        unseen=set(graph);count=0
        while unseen:
            count+=1;todo=[next(iter(unseen))]
            while todo:
                node=todo.pop()
                if node in unseen:unseen.remove(node);todo.extend(graph[node]&unseen)
        return count
    before=components();edges=sum(map(len,graph.values()))//2;cycles_before=edges-len(graph)+before
    edge(('c',ports[0]),('c',ports[1]))
    after=components();cycles_after=sum(map(len,graph.values()))//2-len(graph)+after
    if after!=1 or (mode=='bridge' and before!=2) or (mode!='bridge' and before!=1):raise ValueError('unexpected topology connectivity')
    if mode in ('replacement','replacement-rest','replacement-equilibrium','replacement-flow','replacement-nonlinear','replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded') and cycles_before!=0:raise ValueError('unexpected residual cycle')
    return {'mode':mode,'compartments':ports,'components_before_3d':before,'components_after_3d':after,
            'cycles_before_3d':cycles_before,'cycles_after_3d':cycles_after}


def main():
    directory,output=map(Path,sys.argv[1:3]); ns=tuple(map(int,sys.argv[4:])) if len(sys.argv)>4 else (10,20,40,80)
    if len(ns)<2 or any(n<=0 for n in ns) or any(b<=a for a,b in zip(ns,ns[1:])):raise ValueError('expected at least two increasing positive step counts')
    duration=float(sys.argv[3]) if len(sys.argv)>3 else 0.0001
    if not math.isfinite(duration) or duration<=0:raise ValueError('invalid audit duration')
    cases=[json.loads((directory/f'case-{n}.json').read_text()) for n in ns]
    baseline=cases[0]['initial'];initial=initial_audit(baseline)
    topology=topology_audit(cases[0]['topology']);ports=topology['compartments']
    geometry=port_geometry_audit(baseline,ports)
    rest=None
    if topology['mode'] in ('replacement-rest','replacement-equilibrium','replacement-flow','replacement-nonlinear','replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded'):
        volumes=np.asarray(baseline['circuit_volumes_m3']);reference=np.asarray(baseline['reference_circuit_volumes_m3'])
        excluded=ports+([2] if topology['mode'] in ('replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded') else [])
        if len(reference)!=8 or np.max(np.abs(np.delete(volumes-reference,excluded)))>1e-18:
            raise ValueError('unexpected change to other circuit compartments')
        if abs(sum(volumes[ports])-sum(reference[ports]))>1e-18:
            raise ValueError('pulmonary volume redistribution is not conservative')
        expected_difference=1. if topology['mode'] in ('replacement-flow','replacement-nonlinear','replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded') else 0.
        if np.max(np.abs(baseline['body_force']))!=0 or abs(baseline['circuit_pressure_pa'][5]-baseline['circuit_pressure_pa'][6]-expected_difference)>1e-9:
            raise ValueError('rest startup is not pressure-balanced without body force')
        rest={'initial_port_pressure_difference_pa':baseline['circuit_pressure_pa'][5]-baseline['circuit_pressure_pa'][6],
              'pulmonary_volume_change_m3':float(sum(volumes[ports])-sum(reference[ports])),
              'maximum_body_force_n_m3':float(np.max(np.abs(baseline['body_force'])))}
    for case,n in zip(cases,ns):
        if case['schema']!='tetra-p2-fsi-cardiac-startup-v1' or len(case['steps'])!=n:raise ValueError('missing case')
        if case['topology']!=cases[0]['topology']:raise ValueError('topology differs across cases')
        d=case['initial'];rows=case['steps'];dt=d['dt'];limit=case['limits']
        if topology['mode'] in ('replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded') and d.get('viscous_form')!='symmetric_gradient':raise ValueError('incorrect viscous form')
        if len(d['circuit_pressure_pa']) != 8 or len(case['final']['circuit_pressures_pa']) != 8:
            raise ValueError('unexpected circuit dimension')
        for name in ('vertices','cells','pressure','velocity','initial_velocity','body_force','momentum_residual_n','solid_force_n','circuit_pressure_pa','circuit_volumes_m3','initial_solid_displacement_m'):
            if not np.array_equal(np.asarray(d[name]),np.asarray(baseline[name])):raise ValueError('initial states differ')
        if abs(case['final']['time_s']-duration)>1e-13:raise ValueError('wrong final time')
        if sum(x['fsi_evaluations'] for x in rows)!=case['usage']['fsi_evaluations'] or sum(x['network_steps'] for x in rows)!=case['usage']['network_steps']:
            raise ValueError('work totals mismatch')
        if 'admitted_sparse_work' in case['usage']:
            work=case['usage']
            if work['admitted_sparse_work']!=work['fsi_evaluations']*work['per_fsi_evaluation_sparse_work_bound'] or work['admitted_sparse_work']>work['maximum_admitted_sparse_work']:
                raise ValueError('admitted sparse work mismatch')
        if max(abs(x['maximum_pressure_residual_pa']) for x in rows)>limit['pressure_tolerance_pa']:raise ValueError('pressure matching')
        if max(abs(x['cumulative_volume_change_m3']) for x in rows)>limit['cumulative_volume_tolerance_m3']:raise ValueError('volume accounting')
        if max(abs(x['energy_balance_residual_j']) for x in rows)>1e-12:raise ValueError('discrete energy ledger')
        for row in rows:
            if 'pressure_nonlinear_backtracks' in row:
                if row['pressure_nonlinear_backtracks']<0 or row['fsi_evaluations']-row['network_evaluations']!=row['pressure_nonlinear_backtracks']:
                    raise ValueError('rejected pressure-trial work not accounted')
            if not all(math.isfinite(row[k]) for k in ('time_s','maximum_pressure_residual_pa','cumulative_volume_change_m3','fsi_volume_error_m3','energy_balance_residual_j')):
                raise ValueError('nonfinite step diagnostic')
            if any(len(row[k])!=2 for k in ('port_pressures_pa','source_start_m3_s','source_end_m3_s','port_relative_volumes_m3')):
                raise ValueError('unexpected port dimension')
            if not all(math.isfinite(v) for k in ('port_pressures_pa','source_start_m3_s','source_end_m3_s','port_relative_volumes_m3') for v in row[k]):
                raise ValueError('nonfinite port output')
            row_dt=row.get('dt_s',dt)
            if not math.isfinite(row_dt) or row_dt<=0 or any(abs(.5*(a+b)*row_dt-v)>1e-24 for a,b,v in zip(row['source_start_m3_s'],row['source_end_m3_s'],row['port_relative_volumes_m3'])):
                raise ValueError('source integral mismatch')
            if topology['mode'] in ('replacement-nonlinear','replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded'):
                nd=d['steady_navier_stokes_initialization']
                if not (1<=row['nonlinear_solves']<=nd['nonlinear_maximum_solves']) or not all(math.isfinite(row[k]) for k in ('nonlinear_defect_n','nonlinear_scale_n')) or row['nonlinear_defect_n']>nd['nonlinear_absolute_tolerance_n']+nd['nonlinear_relative_tolerance']*row['nonlinear_scale_n']:
                    raise ValueError('accepted nonlinear step did not meet defect tolerance')
        if max(abs(a-case['final']['circuit_pressures_pa'][i]) for a,i in zip(rows[-1]['port_pressures_pa'],ports))>limit['pressure_tolerance_pa']:
            raise ValueError('final port mismatch')
        elastance=case['cardiac_elastance']
        def expected_elastance(t):
            phase=(t/elastance['period_s']-elastance['phase'])%1
            active=math.sin(math.pi*phase/elastance['active_fraction'])**2 if phase<elastance['active_fraction'] else 0.
            return elastance['minimum_pa_per_m3']+(elastance['maximum_pa_per_m3']-elastance['minimum_pa_per_m3'])*active
        expected=expected_elastance(case['final']['time_s'])
        if abs(elastance['final_pa_per_m3']-expected)>1e-7 or not any(expected_elastance(row['time_s'])>elastance['initial_pa_per_m3'] for row in rows):
            raise ValueError('cardiac activation not exercised')
        if np.max(np.abs(flat(case['final']['solid_displacement_m'])))<1e-12 or np.max(np.abs(flat(case['final']['fluid_velocity_m_s'])))<1e-8:
            raise ValueError('moving coupled response not exercised')
    differences={}
    for field in ('fluid_velocity_m_s','fluid_pressure_pa','solid_displacement_m','solid_velocity_m_s','circuit_pressures_pa'):
        vals=[flat(c['final'][field]) for c in cases]
        if any(v.shape!=vals[0].shape for v in vals):raise ValueError('shape mismatch')
        ds=[float(np.max(np.abs(a-b))) for a,b in zip(vals,vals[1:])]
        differences[field]={'successive_max_abs':ds,'strictly_decreasing':all(a>b for a,b in zip(ds,ds[1:])) if len(ds)>1 else None}
    if rest is not None:
        rest['final_port_pressure_differences_pa']=[c['final']['circuit_pressures_pa'][5]-c['final']['circuit_pressures_pa'][6] for c in cases]
        if min(rest['final_port_pressure_differences_pa'])<0.01:raise ValueError('circuit did not develop a pressure difference')
        rest['opposite_signed_integrated_exchange_steps']=[sum(a*b<0 for a,b in (s['port_relative_volumes_m3'] for s in c['steps'])) for c in cases]
        rest['total_port_relative_volumes_m3']=[np.sum([s['port_relative_volumes_m3'] for s in c['steps']],axis=0).tolist() for c in cases]
    equilibrium=solid_equilibrium_audit(baseline) if topology['mode'] in ('replacement-equilibrium','replacement-flow','replacement-nonlinear','replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded') else None
    initial_flow=None
    if topology['mode'] in ('replacement-flow','replacement-nonlinear','replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded'):
        low=initial_flow_audit(baseline,8);high=initial_flow_audit(baseline,12)
        if high[0]>=-1e-12 or high[1]<=1e-12 or abs(sum(high))>1e-16 or max(abs(a-b) for a,b in zip(low,high))>1e-18:
            raise ValueError('initial steady port flow failed')
        initial_flow={'port_flows_m3_s':high,'net_flow_m3_s':sum(high),
            'quadrature_difference_m3_s':max(abs(a-b) for a,b in zip(low,high)),
            'maximum_speed_component_m_s':float(np.max(np.abs(baseline['velocity']))),
            'indicative_reynolds_rho_umax_1mm_over_mu':float(baseline['rho']*np.max(np.abs(baseline['velocity']))*0.001/baseline['mu'])}
        continuity=initial_continuity_audit(baseline,8);continuity_low=initial_continuity_audit(baseline,6)
        if continuity['maximum_weak_divergence_m3_s']>1e-16 or max(abs(continuity[k]-continuity_low[k]) for k in continuity)>1e-16:
            raise ValueError('initial continuity audit failed')
        initial_flow['independent_continuity']=continuity
    if topology['mode'] in ('replacement-nonlinear','replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded'):
        nd=baseline['steady_navier_stokes_initialization']
        if nd['nonlinear_solves']<2 or nd['nonlinear_defect_n']>nd['nonlinear_absolute_tolerance_n']+nd['nonlinear_relative_tolerance']*nd['nonlinear_scale_n']:
            raise ValueError('initial nonlinear solve did not converge')
    allocations=[initial_volume_balance_audit(c['initial'],port_geometry_audit(c['initial'],ports),c['final'],c['steps'][-1],c['limits']['cumulative_volume_tolerance_m3']) for c in cases] if topology['mode'] in ('replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded') else None
    scope=('synthetic short nonlinear Navier-Stokes startup with time-varying 0D chambers; not anatomical or clinical' if topology['mode'] in ('replacement-nonlinear','replacement-balanced','replacement-cauchy','replacement-cauchy-traction','replacement-cauchy-preloaded') else ('synthetic short zero-body-force startup with time-varying 0D chambers; not anatomical or clinical' if rest is not None else 'synthetic short startup with an artificial balancing force and time-varying 0D chambers; not anatomical or clinical'))
    result={'scope':scope,
        'steps':list(ns),'duration_s':duration,'topology_audit':topology,'initial_load_audit':initial,'port_geometry_audit':geometry,'successive_differences':differences,
        'zero_force_startup_audit':rest,'solid_equilibrium_audit':equilibrium,'initial_flow_audit':initial_flow,'initial_volume_balance_audit':allocations,
        'elastance_initial_pa_per_m3':cases[0]['cardiac_elastance']['initial_pa_per_m3'],
        'elastance_final_pa_per_m3':cases[0]['cardiac_elastance']['final_pa_per_m3'],
        'maximum_pressure_residual_pa':max(abs(s['maximum_pressure_residual_pa']) for c in cases for s in c['steps']),
        'maximum_cumulative_volume_change_m3':max(abs(s['cumulative_volume_change_m3']) for c in cases for s in c['steps']),
        'maximum_fsi_port_volume_error_m3':max(abs(s['fsi_volume_error_m3']) for c in cases for s in c['steps']),
        'maximum_reported_discrete_energy_residual_j':max(abs(s['energy_balance_residual_j']) for c in cases for s in c['steps']),
        'checks_passed':True}
    output.write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
