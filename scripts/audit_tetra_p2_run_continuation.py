#!/usr/bin/env python3
"""Compare uninterrupted and resumed coupled runs and independently reconstruct volume."""
import json,math,sys
from pathlib import Path
import numpy as np

def net(segments):
    volumes=[]
    for s in segments:
        a=s['cell_areas_m2']; length=s['length_m']
        if not a or not math.isfinite(length) or length<=0 or any(not math.isfinite(x) or x<=0 for x in a):raise ValueError('network storage')
        volumes.append(math.fsum(a)*length/len(a))
    return volumes

def cell_volumes(points,cells):
    xyz=np.asarray(points);return [abs(float(np.linalg.det((xyz[c[1:]]-xyz[c[0]]).T)))/6 for c in cells]

def main():
    whole,split,out=map(Path,sys.argv[1:4]);a=json.loads(whole.read_text());b=json.loads(split.read_text());n=len(a['steps'])
    if a['batch_partition']!=[n] or b['batch_partition']!=[n//2,n-n//2] or n<2:raise ValueError('partition')
    if {k:v for k,v in a.items() if k!='batch_partition'}!={k:v for k,v in b.items() if k!='batch_partition'}:raise ValueError('split run differs from uninterrupted run')
    initial=a['initial'];frames=a['wall_shear']['history_frames'];rows=a['steps'];ledger=a['run_ledger'];usage=a['usage'];cells=np.asarray(initial['cells'])
    if len(frames)!=n+1:raise ValueError('frame count')
    base_c=initial['circuit_volumes_m3'];base_n=net(initial['initial_volume_balance']['network_segments']);base_f=cell_volumes(initial['vertices'],cells)
    if abs(math.fsum([*base_c,*base_n])-ledger['initial_circulation_volume_m3'])>1e-17 or abs(math.fsum(base_f)-ledger['initial_fluid_volume_m3'])>1e-22:raise ValueError('initial ledger')
    maximum_difference=0.;max_target_difference=0.;target=initial['initial_volume_balance']['target_total_m3']
    for frame,row in zip(frames[1:],rows):
        cc=frame['circuit_volumes_m3'];nn=net(frame['network_segments']);ff=cell_volumes(frame['vertices_m'],cells)
        if len(cc)!=len(base_c) or len(nn)!=len(base_n) or len(ff)!=len(base_f):raise ValueError('storage topology')
        delta=math.fsum([*(x-y for x,y in zip(cc,base_c)),*(x-y for x,y in zip(nn,base_n)),*(x-y for x,y in zip(ff,base_f))]);difference=abs(delta-row['cumulative_volume_change_m3']);maximum_difference=max(maximum_difference,difference)
        combined=math.fsum([*cc,*nn,*ff]);max_target_difference=max(max_target_difference,abs(combined-target))
        if difference>1e-17 or abs(row['cumulative_volume_change_m3'])>ledger['maximum_cumulative_volume_error_m3']:raise ValueError('cumulative volume')
    if sum(s['fsi_evaluations'] for s in rows)!=usage['fsi_evaluations'] or sum(s['network_steps'] for s in rows)!=usage['network_steps'] or usage['admitted_sparse_work']!=usage['fsi_evaluations']*usage['per_fsi_evaluation_sparse_work_bound']:raise ValueError('usage ledger')
    for u,l in (('fsi_evaluations','maximum_fsi_evaluations'),('network_evaluations','maximum_network_evaluations'),('network_steps','maximum_network_steps'),('network_attempts','maximum_network_attempts'),('admitted_sparse_work','maximum_sparse_work')):
        if usage[u]>ledger[l]:raise ValueError('aggregate budget')
    result={'checks_passed':True,'steps':n,'partition':b['batch_partition'],'duration_s':a['final']['time_s'],'initial_circulation_volume_m3':ledger['initial_circulation_volume_m3'],'initial_fluid_volume_m3':ledger['initial_fluid_volume_m3'],'maximum_independent_ledger_difference_m3':maximum_difference,'maximum_rounded_total_target_difference_m3':max_target_difference,'usage':usage,'comparison':'all fields except batch_partition identical','scope':'synthetic short coupled run; floating-point volume accounting, not a continuum conservation proof'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
