#!/usr/bin/env python3
"""Explore the failed development-case cycle comparison without changing its gates."""
import hashlib,json,resource,time
from pathlib import Path
import numpy as np
from check_coronary_cycle_closure import lumped_weights
ROOT=Path('data/coronary-healthy-validation/prepared-v5');OUT=Path('data/coronary-healthy-validation/cycle-mismatch-v1');PREV=Path('docs/evidence/coronary-cycle-closure.json');AUDIT=Path('docs/evidence/coronary-cycle-closure-audit.json');PLAN=Path('docs/coronary-cycle-mismatch-diagnostic-plan.md')
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def decomposition(v0,v1,w):
    v0=np.asarray(v0,dtype=np.float64);v1=np.asarray(v1,dtype=np.float64);w=np.asarray(w,dtype=np.float64)
    if v0.ndim!=2 or v0.shape[1]!=3 or v0.shape!=v1.shape or w.shape!=(len(v0),) or not np.isfinite(v0).all() or not np.isfinite(v1).all() or not np.isfinite(w).all() or np.any(w<=0):raise ValueError('invalid velocity or weights')
    inner=lambda a,b:float(np.dot(w,np.einsum('ij,ij->i',a,b)))
    aa=inner(v0,v0);bb=inner(v1,v1);ab=inner(v0,v1)
    if not np.isfinite(aa+bb+ab) or min(aa,bb)<=0:raise ValueError('zero or nonfinite velocity norm')
    alpha=ab/aa;diff=v1-v0;residual=v1-alpha*v0;relative2=inner(diff,diff)/aa;orthogonal2=inner(residual,residual)/aa
    if not np.isfinite(relative2+orthogonal2):raise ValueError('invalid decomposition')
    return {'initial_weighted_norm':float(np.sqrt(aa)),'final_weighted_norm':float(np.sqrt(bb)),'cosine_similarity':ab/np.sqrt(aa*bb),'final_over_initial_norm':float(np.sqrt(bb/aa)),'fitted_initial_multiplier':alpha,'endpoint_relative_l2':float(np.sqrt(relative2)),'fit_residual_relative_l2':float(np.sqrt(orthogonal2)),'amplitude_component_relative_l2':abs(alpha-1),'identity_discrepancy':abs(relative2-((alpha-1)**2+orthogonal2))}
def quartile_groups(distance,w):
    distance=np.asarray(distance,dtype=float);w=np.asarray(w,dtype=float)
    if distance.ndim!=1 or len(distance)<4 or distance.shape!=w.shape or not np.isfinite(distance).all() or not np.isfinite(w).all() or np.any(distance<0) or np.any(w<=0):raise ValueError('invalid quartile data')
    order=np.argsort(distance,kind='stable');cumulative=np.cumsum(w[order]);total=float(cumulative[-1]);
    if not np.isfinite(total) or total<=0:raise ValueError('invalid quartile weight sum')
    breaks=[0]+[int(np.searchsorted(cumulative,total*i/4,side='left')+1) for i in range(1,4)]+[len(w)]
    if any(a>=b for a,b in zip(breaks,breaks[1:])):raise ValueError('empty weighted quartile')
    groups=np.empty(len(w),dtype=np.uint8)
    for i,(a,b) in enumerate(zip(breaks,breaks[1:])):groups[order[a:b]]=i
    return groups

def phase_scan(fields,steps):
    v=np.asarray(fields,dtype=float);steps=np.asarray(steps)
    if v.ndim!=3 or v.shape[-1]!=3 or len(v)!=201 or len(steps)!=201 or not np.isfinite(v).all() or not np.all(np.diff(steps)==5):raise ValueError('invalid sampled time series')
    base=float(np.linalg.norm(v[0]));cycle=float(np.sqrt(np.mean(np.sum(v*v,axis=(1,2)))))
    if min(base,cycle)<=0 or not np.isfinite(base+cycle):raise ValueError('zero sampled velocity norm')
    rows=[{'source_step':int(steps[i]),'difference_over_initial_norm':float(np.linalg.norm(v[i]-v[0])/base),'difference_over_cycle_rms':float(np.linalg.norm(v[i]-v[0])/cycle)} for i in range(180,201)]
    return {'best':min(rows,key=lambda x:x['difference_over_initial_norm']),'one_sided_candidates':rows,'start_adjacent_over_initial_norm':float(np.linalg.norm(v[1]-v[0])/base),'end_adjacent_over_initial_norm':float(np.linalg.norm(v[-1]-v[-2])/base),'sample_initial_norm':base,'sample_cycle_rms_norm':cycle}
def main():
    start=time.monotonic();OUT.mkdir(parents=True,exist_ok=False);prior=json.loads(PREV.read_text());audit=json.loads(AUDIT.read_text());prep=json.loads((ROOT/'preparation.json').read_text())
    assert prior['case']=='0066_H_CORO_H' and prior['failed_gates']==['end_start_velocity','end_start_mean_free_pressure'] and audit['passed'] and audit['diagnostic_sha256']==sha(PREV) and prior['prepared_manifest_sha256']==sha(ROOT/'preparation.json')
    for name,h in prior['input_sha256'].items():assert sha(ROOT/name)==h
    with np.load(ROOT/'mesh.npz',allow_pickle=False) as d:points=d['positions'];cells=d['cells'];ids=d['sampled_interior_nodes']
    weights,total,minvol=lumped_weights(points,cells)
    with np.load(ROOT/'witness-fields.npz',allow_pickle=False) as d:v0=d['velocity_10020'];v1=d['velocity_11020']
    with np.load(ROOT/'sample.npz',allow_pickle=False) as d:fields=d['fields_source'];steps=d['source_steps'];sample_ids=d['volume_node_ids']
    assert np.array_equal(ids,sample_ids) and np.array_equal(fields[0,:,:3],v0[ids]) and np.array_equal(fields[-1,:,:3],v1[ids]);metric=decomposition(v0,v1,weights)
    np.testing.assert_allclose(metric['endpoint_relative_l2'],prior['full_volume_end_start']['velocity_relative_l2'],rtol=1e-11,atol=1e-13)
    inlet=[p for p in prep['ports'] if p['is_inlet']];assert len(inlet)==1;centroid=np.asarray(inlet[0]['centroid_source']);distance=np.linalg.norm(points-centroid,axis=1);groups=quartile_groups(distance,weights);np.save(OUT/'geometric_groups.npy',groups,allow_pickle=False)
    residual=np.sum((v1-v0)**2,axis=1);baseline=np.sum(v0*v0,axis=1);total_error=float(np.dot(weights,residual));regions=[]
    if total_error<=0:raise ValueError('zero endpoint velocity error')
    for i in range(4):
        mask=groups==i;vol=float(weights[mask].sum());err=float(np.dot(weights[mask],residual[mask]));den=float(np.dot(weights[mask],baseline[mask]));
        if den<=0:raise ValueError('zero regional velocity norm')
        regions.append({'group':i,'node_count':int(mask.sum()),'distance_min_source':float(distance[mask].min()),'distance_max_source':float(distance[mask].max()),'volume_fraction':vol/total,'fraction_squared_error':err/total_error,'local_endpoint_relative_l2':float(np.sqrt(err/den))})
    phases=phase_scan(fields[:,:,:3],steps)
    with np.load(ROOT/'boundary_diagnostics.npz',allow_pickle=False) as d:flow=d['outward_flow_source'];press=d['mean_pressure_source']
    index=next(i for i,p in enumerate(prep['ports']) if p['is_inlet']);mask=np.arange(flow.shape[1])!=index;out=press[:,mask];pc0=out[0]-out[0].mean();pc1=out[-1]-out[-1].mean();pnorm=float(np.linalg.norm(pc0));rms=float(np.sqrt(np.mean(flow[:,index]**2)));anorm=float(np.linalg.norm(out[0]));
    if min(pnorm,rms,anorm)<=0:raise ValueError('zero boundary scale')
    boundaries={'inlet_endpoint_difference_over_cycle_rms':float(abs(flow[-1,index]-flow[0,index])/rms),'outlet_pressure_endpoint_relative_l2':float(np.linalg.norm(out[-1]-out[0])/anorm),'outlet_pressure_mean_free_endpoint_relative_l2':float(np.linalg.norm(pc1-pc0)/pnorm),'outlet_mean_pressure_shift_source':float(out[-1].mean()-out[0].mean())}
    report={'schema':'coronary-cycle-mismatch-diagnostic-v1','case':'0066_H_CORO_H','prior_result_sha256':sha(PREV),'prior_audit_sha256':sha(AUDIT),'input_sha256':prior['input_sha256'],'plan_sha256':sha(PLAN),'script_sha256':sha(__file__),'groups_sha256':sha(OUT/'geometric_groups.npy'),'full_volume':metric,'geometric_quartiles':regions,'sample_phase_exploration':phases,'boundary_conditions':boundaries,'unchanged_failed_gates':prior['failed_gates'],'physical_units_verified':False,'timestamps_verified':False,'clinical_validation':False,'reserved_evaluation_loaded':False,'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'source_volume':total,'minimum_cell_volume_source':minvol}
    with (OUT/'result.json').open('x') as f:json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    with Path('docs/evidence/coronary-cycle-mismatch-diagnostic.json').open('xb') as f:f.write((OUT/'result.json').read_bytes())
    print(json.dumps({'full_volume':metric,'quartiles':regions,'best_phase':phases['best'],'endpoint':phases['one_sided_candidates'][-1],'boundary':boundaries,'wall_seconds':report['wall_seconds']}))
if __name__=='__main__':main()
