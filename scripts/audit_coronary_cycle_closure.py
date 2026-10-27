#!/usr/bin/env python3
"""Independently audit a failed coronary source-cycle closure in two spatial norms."""
import hashlib,json,resource,time
from pathlib import Path
import numpy as np
ROOT=Path('data/coronary-healthy-validation/prepared-v5'); OUT=Path('data/coronary-healthy-validation/cycle-closure-audit-v1');RESULT=Path('docs/evidence/coronary-cycle-closure.json')
def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def field_squares(tetra,volume):
    # Returns mass-lumped and exact P1 integrals, scalar or vector.
    if tetra.ndim==2:
        squares=np.sum(tetra*tetra,axis=1);summed=np.sum(tetra,axis=1)**2
    else:
        squares=np.sum(tetra*tetra,axis=(1,2));summed=np.sum(np.sum(tetra,axis=1)**2,axis=1)
    return float(np.sum(volume*squares/4)),float(np.sum(volume*(squares+summed)/20))
def main():
    start=time.monotonic();OUT.mkdir(parents=True,exist_ok=False);result=json.loads(RESULT.read_text());assert not result['passed_all_diagnostic_gates'] and result['failed_gates']==['end_start_velocity','end_start_mean_free_pressure']
    history=Path('data/coronary-healthy-validation/cycle-closure-v1/check_coronary_cycle_closure.py');assert sha(history)==result['script_sha256'] and sha(ROOT/'preparation.json')==result['prepared_manifest_sha256']
    for name,h in result['input_sha256'].items():assert sha(ROOT/name)==h
    with np.load(ROOT/'mesh.npz',allow_pickle=False) as f:points=f['positions'];cells=f['cells'];indices=f['sampled_interior_nodes']
    with np.load(ROOT/'witness-fields.npz',allow_pickle=False) as f:
        velocities=[f[f'velocity_{step}'] for step in (10020,10520,11020)];pressures=[f[f'pressure_{step}'] for step in (10020,10520,11020)]
    with np.load(ROOT/'sample.npz',allow_pickle=False) as f:sample=f['fields_source'];sample_ids=f['volume_node_ids'];steps=f['source_steps']
    assert np.array_equal(sample_ids,indices) and np.array_equal(steps,np.arange(10020,11021,5)) and np.isfinite(sample).all()
    for i,idx in enumerate([0,100,200]):assert np.array_equal(sample[idx,:,:3],velocities[i][indices]) and np.array_equal(sample[idx,:,3],pressures[i][indices])
    volume=0.;pressure_sums=np.zeros(3)
    for i in range(0,len(cells),50000):
        cell=cells[i:i+50000];x=points[cell];v=np.abs(np.linalg.det(x[:,1:]-x[:,:1]))/6;assert np.all(v>0) and np.isfinite(v).all();volume+=float(v.sum())
        for k in range(3):pressure_sums[k]+=float(np.sum(v*np.sum(pressures[k][cell],axis=1)/4))
    means=pressure_sums/volume; stats=np.zeros((2,3,2))
    # First axis is norm type, second is initial/half-difference/full-difference,
    # third is velocity/mean-free pressure.
    for i in range(0,len(cells),50000):
        cell=cells[i:i+50000];x=points[cell];v=np.abs(np.linalg.det(x[:,1:]-x[:,:1]))/6
        base=velocities[0][cell];pbase=pressures[0][cell]-means[0]
        for j,(vel,pr) in enumerate([(base,pbase),(velocities[1][cell]-base,(pressures[1][cell]-means[1])-pbase),(velocities[2][cell]-base,(pressures[2][cell]-means[2])-pbase)]):
            stats[:,j,0]+=field_squares(vel,v);stats[:,j,1]+=field_squares(pr,v)
    assert (stats>0).all(); ratios=np.sqrt(stats[:,1:,:]/stats[:,0:1,:]);lumped=ratios[0];exact=ratios[1]
    expected=np.array([[result['half_period_control']['velocity_relative_l2'],result['half_period_control']['mean_free_pressure_relative_l2']],[result['full_volume_end_start']['velocity_relative_l2'],result['full_volume_end_start']['mean_free_pressure_relative_l2']]])
    np.testing.assert_allclose(lumped,expected,rtol=1e-10,atol=1e-12);np.testing.assert_allclose(means[[0,2]],[result['full_volume_end_start']['initial_volume_mean_pressure_source'],result['full_volume_end_start']['final_volume_mean_pressure_source']],rtol=1e-11,atol=1e-9)
    with np.load(ROOT/'boundary_diagnostics.npz',allow_pickle=False) as f:flow=f['outward_flow_source'];pressure=f['mean_pressure_source']
    assert flow.shape==pressure.shape==(201,26) and np.isfinite(flow).all() and np.isfinite(pressure).all()
    inlet=next(i for i,p in enumerate(result['boundary']['ports']) if p['is_inlet']);rms=float(np.linalg.norm(flow[:,inlet])/np.sqrt(len(flow)));net=float(np.linalg.norm(np.sum(flow,axis=1))/np.sqrt(len(flow))/rms);end=float(np.linalg.norm(flow[-1]-flow[0])/np.linalg.norm(flow[0]))
    np.testing.assert_allclose([net,end],[result['boundary']['rms_net_over_inlet_rms'],result['boundary']['endpoint_port_vector_relative_l2']],rtol=1e-11,atol=1e-14)
    for i,port in enumerate(result['boundary']['ports']):
        q_rms=float(np.linalg.norm(flow[:,i])/np.sqrt(len(flow)));np.testing.assert_allclose(q_rms,port['cycle_rms_source_flow'],rtol=1e-12,atol=1e-15)
        np.testing.assert_allclose(flow[-1,i]-flow[0,i],port['endpoint_difference_source_flow'],rtol=1e-11,atol=1e-14)
    sampled_velocity=sample[:,:,:3];sampled_end_diff=float(np.linalg.norm(sampled_velocity[-1]-sampled_velocity[0]));sampled_start_norm=float(np.linalg.norm(sampled_velocity[0]));sampled_cycle_rms=float(np.sqrt(np.mean(np.sum(sampled_velocity**2,axis=(1,2)))))
    audit={'schema':'coronary-cycle-closure-audit-v1','passed':True,'diagnostic_sha256':sha(RESULT),'historical_script_sha256':sha(history),'audit_script_sha256':sha(__file__),'plan_sha256':sha('docs/coronary-cycle-closure-audit-plan.md'),'input_sha256':result['input_sha256'],'source_volume':volume,'lumped_half_and_endpoint_relative_l2':lumped.tolist(),'exact_p1_half_and_endpoint_relative_l2':exact.tolist(),'sample_unweighted_endpoint_over_start':sampled_end_diff/sampled_start_norm,'sample_unweighted_endpoint_over_cycle_rms':sampled_end_diff/sampled_cycle_rms,'boundary_rms_net_over_inlet_rms':net,'boundary_endpoint_vector_difference':end,'diagnostic_failed_gates':result['failed_gates'],'physical_units_verified':False,'timestamps_verified':False,'clinical_validation':False,'reserved_evaluation_loaded':False,'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    with (OUT/'audit.json').open('x') as f:json.dump(audit,f,indent=2,allow_nan=False);f.write('\n')
    with Path('docs/evidence/coronary-cycle-closure-audit.json').open('xb') as f:f.write((OUT/'audit.json').read_bytes())
    print(json.dumps({'audit_passed':True,'failed_gates':result['failed_gates'],'lumped':lumped.tolist(),'exact_p1':exact.tolist(),'sample_endpoint_over_cycle_rms':audit['sample_unweighted_endpoint_over_cycle_rms'],'wall_seconds':audit['wall_seconds'],'peak_rss_kib':audit['peak_rss_kib']}))
if __name__=='__main__':main()
