#!/usr/bin/env python3
"""Source-unit cycle-closure and boundary balance on an acquired development case."""
import argparse,hashlib,json,resource,time
from pathlib import Path
import numpy as np

CASE='0066_H_CORO_H';STEPS=(10020,10520,11020); PREP=Path('data/coronary-healthy-validation/prepared-v5'); TIME=Path('docs/evidence/coronary-healthy-time-consistency.json');PLAN=Path('docs/coronary-cycle-closure-plan.md')

def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def weighted_norm(x,w):
    x=np.asarray(x,dtype=np.float64);w=np.asarray(w,dtype=np.float64)
    if x.ndim not in (1,2) or len(x)!=len(w) or not np.isfinite(x).all() or not np.isfinite(w).all() or np.any(w<=0):raise ValueError('invalid weighted field')
    squares=x*x if x.ndim==1 else np.einsum('ij,ij->i',x,x)
    out=float(np.sqrt(np.dot(w,squares)))
    if not np.isfinite(out):raise ValueError('weighted norm overflow')
    return out

def field_comparison(v0,p0,v1,p1,weights):
    weights=np.asarray(weights,dtype=float); p0=np.asarray(p0,dtype=float);p1=np.asarray(p1,dtype=float)
    v0=np.asarray(v0,dtype=float);v1=np.asarray(v1,dtype=float)
    if v0.ndim!=2 or v0.shape[1]!=3 or v0.shape!=v1.shape or len(v0)!=len(weights):raise ValueError('invalid velocity shapes')
    if p0.shape!=p1.shape or p0.ndim!=1 or len(p0)!=len(weights) or not np.isfinite(p0).all() or not np.isfinite(p1).all():raise ValueError('invalid pressures')
    total=float(weights.sum());
    if not np.isfinite(total) or total<=0:raise ValueError('invalid weights')
    m0=float(np.dot(weights,p0)/total);m1=float(np.dot(weights,p1)/total);vnorm=weighted_norm(v0,weights);pnorm=weighted_norm(p0-m0,weights);rawnorm=weighted_norm(p0,weights)
    if min(vnorm,pnorm,rawnorm)<=0:raise ValueError('zero comparison norm')
    return {'velocity_relative_l2':weighted_norm(np.asarray(v1)-v0,weights)/vnorm,'mean_free_pressure_relative_l2':weighted_norm((p1-m1)-(p0-m0),weights)/pnorm,'absolute_pressure_relative_l2':weighted_norm(p1-p0,weights)/rawnorm,'initial_volume_mean_pressure_source':m0,'final_volume_mean_pressure_source':m1,'volume_mean_pressure_difference_source':m1-m0}

def lumped_weights(points,cells,chunk_size=65536):
    p=np.asarray(points);cells=np.asarray(cells)
    if p.ndim!=2 or p.shape[1]!=3 or cells.ndim!=2 or cells.shape[1]!=4 or not np.isfinite(p).all() or not np.issubdtype(cells.dtype,np.integer) or len(p)==0 or len(cells)==0 or not (1<=chunk_size<=100000):raise ValueError('invalid mesh')
    w=np.zeros(len(p));total=0.;min_volume=float('inf')
    for begin in range(0,len(cells),chunk_size):
        c=cells[begin:begin+chunk_size];
        if np.any(c<0) or np.any(c>=len(p)):raise ValueError('invalid cell index')
        x=p[c];v=np.abs(np.einsum('ij,ij->i',x[:,1]-x[:,0],np.cross(x[:,2]-x[:,0],x[:,3]-x[:,0])))/6
        if not np.isfinite(v).all() or np.any(v<=0):raise ValueError('invalid cell volume')
        min_volume=min(min_volume,float(v.min()));total+=float(v.sum())
        for axis in range(4):np.add.at(w,c[:,axis],v/4)
    if not np.isfinite(w).all() or np.any(w<=0) or not np.isfinite(total) or total<=0:raise ValueError('invalid node volume')
    return w,total,min_volume

def boundary_metrics(flow,ports):
    flow=np.asarray(flow,dtype=float)
    if flow.ndim!=2 or flow.shape[1]!=len(ports) or flow.shape[0]<2 or not np.isfinite(flow).all():raise ValueError('invalid boundary flow')
    inlet=[i for i,p in enumerate(ports) if p['is_inlet']]
    if len(inlet)!=1:raise ValueError('invalid inlet identity')
    inlet_rms=float(np.sqrt(np.mean(flow[:,inlet[0]]**2)));vector_norm=float(np.linalg.norm(flow[0]));
    if min(inlet_rms,vector_norm)<=0 or not np.isfinite(inlet_rms+vector_norm):raise ValueError('zero or invalid boundary norm')
    rms=np.sqrt(np.mean(flow**2,axis=0));diff=flow[-1]-flow[0]; scale=float(rms.max());floor=scale*1e-8
    records=[]
    for i,p in enumerate(ports):
        records.append({'label':p['label'],'name':p['name'],'is_inlet':p['is_inlet'],'cycle_rms_source_flow':float(rms[i]),'endpoint_difference_source_flow':float(diff[i]),'endpoint_difference_over_cycle_rms':float(abs(diff[i])/rms[i]) if rms[i]>floor else None,'low_flow_below_relative_floor':bool(rms[i]<=floor)})
    return {'rms_net_over_inlet_rms':float(np.sqrt(np.mean(flow.sum(axis=1)**2))/inlet_rms),'endpoint_port_vector_relative_l2':float(np.linalg.norm(diff)/vector_norm),'inlet_rms_source_flow':inlet_rms,'low_flow_floor_source':floor,'ports':records}

def run(out,evidence):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False);prep_path=PREP/'preparation.json';prep=json.loads(prep_path.read_text());time_record=json.loads(TIME.read_text())
    assert prep['case']==CASE and prep['split']=='training_candidate' and not prep['physical_units_verified'] and not prep['timestamps_verified'] and not prep['evaluation_assets_loaded']
    assert time_record['case']==CASE and time_record['prepared_manifest_sha256']==sha(prep_path) and time_record['results']['consistent_with_hypothesis'] and not time_record['physical_units_verified'] and not time_record['timestamps_verified']
    files=['mesh.npz','sample.npz','witness-fields.npz','boundary_diagnostics.npz','conditions.npz','field-contract.json'];hashes={}
    for name in files:
        hashes[name]=sha(PREP/name);assert hashes[name]==prep['output_sha256'][name]
    with np.load(PREP/'mesh.npz',allow_pickle=False) as data: points=data['positions'];cells=data['cells'];sample_ids=data['sampled_interior_nodes'];global_ids=data['global_node_ids']
    assert points.shape==(701795,3) and cells.shape==(3831813,4)
    weights,volume,min_volume=lumped_weights(points,cells)
    with np.load(PREP/'sample.npz',allow_pickle=False) as data:
        sampled=data['fields_source'];ids=data['volume_node_ids'];steps=data['source_steps'];sample_weights=data['nodal_volume_source_cubed'];positions=data['positions_source'];gids=data['global_node_ids']
    assert sampled.shape==(201,2048,4) and np.isfinite(sampled).all() and np.array_equal(steps,np.arange(10020,11021,5)) and np.array_equal(ids,sample_ids) and np.array_equal(gids,global_ids[ids]) and np.array_equal(positions,points[ids])
    np.testing.assert_allclose(weights[ids],sample_weights,rtol=3e-12,atol=1e-15)
    fields={}
    with np.load(PREP/'witness-fields.npz',allow_pickle=False) as data:
        for frame,step in zip([0,100,200],STEPS):
            v=data[f'velocity_{step}'];p=data[f'pressure_{step}'];assert v.shape==(len(points),3) and p.shape==(len(points),) and np.isfinite(v).all() and np.isfinite(p).all()
            assert np.array_equal(sampled[frame,:,:3],v[ids]) and np.array_equal(sampled[frame,:,3],p[ids]);fields[step]=(v,p)
    with np.load(PREP/'boundary_diagnostics.npz',allow_pickle=False) as data:flow=data['outward_flow_source'];pressure=data['mean_pressure_source']
    with np.load(PREP/'conditions.npz',allow_pickle=False) as data:inlet=data['inlet_outward_flow_source'];outlet=data['outlet_pressure_source']
    ports=prep['ports'];assert len(ports)==26 and flow.shape==pressure.shape==(201,26) and np.isfinite(pressure).all(); inlet_index=next(i for i,p in enumerate(ports) if p['is_inlet']);assert np.array_equal(inlet,flow[:,inlet_index]) and np.array_equal(outlet,np.delete(pressure,inlet_index,axis=1))
    full=field_comparison(*fields[STEPS[0]],*fields[STEPS[2]],weights);control=field_comparison(*fields[STEPS[0]],*fields[STEPS[1]],weights);boundary=boundary_metrics(flow,ports)
    gates={'source_hashes_and_field_correspondence':True,'end_start_velocity':full['velocity_relative_l2']<=.01,'end_start_mean_free_pressure':full['mean_free_pressure_relative_l2']<=.01,'end_start_port_flow_vector':boundary['endpoint_port_vector_relative_l2']<=.01,'boundary_mass_balance':boundary['rms_net_over_inlet_rms']<=.01,'half_period_velocity_control':control['velocity_relative_l2']>=.10}
    result={'schema':'coronary-cycle-closure-v1','case':CASE,'split':'training_candidate','plan_sha256':sha(PLAN),'script_sha256':sha(__file__),'prepared_manifest_sha256':sha(prep_path),'input_sha256':hashes,'source_time_record_sha256':sha(TIME),'source_steps':list(STEPS),'node_count':len(points),'tetrahedron_count':len(cells),'sample_count':len(ids),'source_volume':volume,'minimum_tetrahedron_volume_source':min_volume,'full_volume_end_start':full,'half_period_control':control,'boundary':boundary,'gates':gates,'passed_all_diagnostic_gates':all(gates.values()),'failed_gates':[k for k,v in gates.items() if not v],'source_units_status':'unverified','timestamps_verified':False,'physical_units_verified':False,'clinical_validation':False,'independent_patient_validation':False,'reserved_evaluation_loaded':False,'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    with (out/'results.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    with evidence.open('xb') as f:f.write((out/'results.json').read_bytes())
    print(json.dumps({'passed':result['passed_all_diagnostic_gates'],'failed_gates':result['failed_gates'],'full':full,'half':control,'boundary_summary':{k:v for k,v in boundary.items() if k!='ports'},'wall_seconds':result['wall_seconds'],'peak_rss_kib':result['peak_rss_kib']}))
    return 0 if result['passed_all_diagnostic_gates'] else 2
if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);parser.add_argument('--evidence',type=Path,default=Path('docs/evidence/coronary-cycle-closure.json'));args=parser.parse_args();raise SystemExit(run(args.output,args.evidence))
