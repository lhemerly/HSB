#!/usr/bin/env python3
"""Independently reconstruct combined circuit, network, and moving-fluid volume."""
import json,math,sys
from pathlib import Path
import numpy as np
from audit_tetra_p2_run_continuation import net,cell_volumes


def audit(path):
    a=json.loads(path.read_text());initial=a['initial'];frames=a['wall_shear']['history_frames'];rows=a['steps'];ledger=a['run_ledger'];usage=a['usage'];cells=np.asarray(initial['cells'])
    if not rows or len(frames)!=len(rows)+1:raise ValueError('frame count')
    base_c=initial['circuit_volumes_m3'];base_n=net(initial['initial_volume_balance']['network_segments']);base_f=cell_volumes(initial['vertices'],cells)
    if abs(math.fsum([*base_c,*base_n])-ledger['initial_circulation_volume_m3'])>1e-17 or abs(math.fsum(base_f)-ledger['initial_fluid_volume_m3'])>1e-22:raise ValueError('initial ledger')
    largest=0.;target_difference=0.;target=initial['initial_volume_balance']['target_total_m3'];previous_time=frames[0]['time_s']
    for frame,row in zip(frames[1:],rows):
        cc=frame['circuit_volumes_m3'];nn=net(frame['network_segments']);ff=cell_volumes(frame['vertices_m'],cells)
        if len(cc)!=len(base_c) or len(nn)!=len(base_n) or len(ff)!=len(base_f):raise ValueError('storage topology')
        delta=math.fsum([*(x-y for x,y in zip(cc,base_c)),*(x-y for x,y in zip(nn,base_n)),*(x-y for x,y in zip(ff,base_f))])
        largest=max(largest,abs(delta-row['cumulative_volume_change_m3']));target_difference=max(target_difference,abs(math.fsum([*cc,*nn,*ff])-target))
        if abs(delta-row['cumulative_volume_change_m3'])>1e-17 or abs(row['cumulative_volume_change_m3'])>ledger['maximum_cumulative_volume_error_m3']:raise ValueError('cumulative volume')
        if row['fsi_evaluations']-row['network_evaluations']!=row['pressure_nonlinear_backtracks']:raise ValueError('rejected trial accounting')
        dt=row.get('dt_s',frame['time_s']-previous_time)
        if not math.isfinite(dt) or dt<=0 or abs(previous_time+dt-frame['time_s'])>1e-13:raise ValueError('step time')
        if any(abs(.5*(a+b)*dt-v)>1e-24 for a,b,v in zip(row['source_start_m3_s'],row['source_end_m3_s'],row['port_relative_volumes_m3'])):raise ValueError('source integral')
        previous_time=frame['time_s']
    if sum(s['fsi_evaluations'] for s in rows)!=usage['fsi_evaluations'] or sum(s['network_steps'] for s in rows)!=usage['network_steps'] or usage['admitted_sparse_work']!=usage['fsi_evaluations']*usage['per_fsi_evaluation_sparse_work_bound']:raise ValueError('usage ledger')
    retry=a.get('retry',{});reservations=retry.get('reservations',{});rejections=retry.get('rejections',[]);per_attempt=retry.get('per_attempt',{})
    if retry.get('enabled',False):
        if any(not x['reservation_charged'] for x in rejections):raise ValueError('unreserved rejection')
        if any(reservations[k]!=len(rejections)*v for k,v in per_attempt.items()):raise ValueError('retry reservation mismatch')
        for i,rejection in enumerate(rejections,1):
            if rejection['reserved_fsi_evaluations']!=i*per_attempt['fsi_evaluations'] or rejection['reserved_sparse_work']!=i*per_attempt['admitted_sparse_work']:
                raise ValueError('retry reservation history mismatch')
    for used,limit in (('fsi_evaluations','maximum_fsi_evaluations'),('network_evaluations','maximum_network_evaluations'),('network_steps','maximum_network_steps'),('network_attempts','maximum_network_attempts'),('admitted_sparse_work','maximum_sparse_work'),('admitted_structural_cell_applications','maximum_structural_cell_applications'),('admitted_harmonic_cell_applications','maximum_harmonic_cell_applications'),('admitted_jacobian_subintervals','maximum_jacobian_subintervals')):
        if used in usage and limit in ledger and usage[used]+reservations.get(used,0)>ledger[limit]:raise ValueError('aggregate budget')
    return {'checks_passed':True,'steps':len(rows),'duration_s':a['final']['time_s'],'maximum_independent_ledger_difference_m3':largest,'maximum_rounded_total_target_difference_m3':target_difference,'pressure_nonlinear_backtracks':sum(s['pressure_nonlinear_backtracks'] for s in rows),'retry_rejections':len(rejections),'retry_reservations':reservations,'usage':usage,'scope':'synthetic coupled run; floating-point volume accounting, not a continuum conservation proof'}

if __name__=='__main__':
    path,out=map(Path,sys.argv[1:3]);result=audit(path)
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result,allow_nan=False))
