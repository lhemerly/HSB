#!/usr/bin/env python3
"""Independently reconstruct exploratory coronary mismatch from cell integrals."""
import hashlib,json,resource,time
from pathlib import Path
import numpy as np
ROOT=Path('data/coronary-healthy-validation/prepared-v5');SRC=Path('data/coronary-healthy-validation/cycle-mismatch-v1');OUT=Path('data/coronary-healthy-validation/cycle-mismatch-audit-v1');REPORT=Path('docs/evidence/coronary-cycle-mismatch-diagnostic.json')
def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def main():
    start=time.monotonic();OUT.mkdir(parents=True,exist_ok=False);r=json.loads(REPORT.read_text());prior=json.loads(Path('docs/evidence/coronary-cycle-closure.json').read_text());audit=json.loads(Path('docs/evidence/coronary-cycle-closure-audit.json').read_text());assert r['prior_result_sha256']==sha('docs/evidence/coronary-cycle-closure.json') and r['prior_audit_sha256']==sha('docs/evidence/coronary-cycle-closure-audit.json') and audit['passed'] and r['unchanged_failed_gates']==prior['failed_gates']
    assert sha(SRC/'geometric_groups.npy')==r['groups_sha256'] and sha('scripts/diagnose_coronary_cycle_mismatch.py')==r['script_sha256']
    for name,h in r['input_sha256'].items():assert sha(ROOT/name)==h
    with np.load(ROOT/'mesh.npz',allow_pickle=False) as f:p=f['positions'];cells=f['cells']
    with np.load(ROOT/'witness-fields.npz',allow_pickle=False) as f:u=f['velocity_10020'];v=f['velocity_11020']
    groups=np.load(SRC/'geometric_groups.npy',allow_pickle=False);assert groups.shape==(len(p),) and groups.dtype==np.uint8 and set(np.unique(groups))=={0,1,2,3}
    prep=json.loads((ROOT/'preparation.json').read_text());inlet=next(x for x in prep['ports'] if x['is_inlet']);dist=np.linalg.norm(p-np.asarray(inlet['centroid_source']),axis=1)
    for i in range(3):assert dist[groups==i].max()<=dist[groups==i+1].min()
    # Integrate nodal moments directly per cell; no node-weight construction.
    vol=0.;uu=vv=uv=0.;regions=np.zeros((4,3));max_nodal=0.
    for i in range(0,len(cells),50000):
        cell=cells[i:i+50000];xyz=p[cell];tet=np.abs(np.linalg.det(xyz[:,1:]-xyz[:,:1]))/6.;assert np.isfinite(tet).all() and np.all(tet>0);q=tet[:,None]/4.;a=u[cell];b=v[cell]
        un=np.einsum('...i,...i->...',a,a);vn=np.einsum('...i,...i->...',b,b);dot=np.einsum('...i,...i->...',a,b);delta=np.einsum('...i,...i->...',b-a,b-a);vol+=float(np.sum(tet));uu+=float(np.sum(q*un));vv+=float(np.sum(q*vn));uv+=float(np.sum(q*dot));labels=groups[cell]
        for group in range(4):
            select=labels==group;regions[group,0]+=float(np.sum(q*select));regions[group,1]+=float(np.sum(q*select*delta));regions[group,2]+=float(np.sum(q*select*un))
    alpha=uv/uu;calc={'initial_weighted_norm':np.sqrt(uu),'final_weighted_norm':np.sqrt(vv),'cosine_similarity':uv/np.sqrt(uu*vv),'final_over_initial_norm':np.sqrt(vv/uu),'fitted_initial_multiplier':alpha,'endpoint_relative_l2':np.sqrt((uu+vv-2*uv)/uu),'fit_residual_relative_l2':np.sqrt((vv-2*alpha*uv+alpha*alpha*uu)/uu),'amplitude_component_relative_l2':abs(alpha-1)}
    for key,value in calc.items():np.testing.assert_allclose(value,r['full_volume'][key],rtol=1e-10,atol=1e-12)
    total_error=float(regions[:,1].sum());outgroups=[]
    for i,g in enumerate(r['geometric_quartiles']):
        values=[regions[i,0]/vol,regions[i,1]/total_error,np.sqrt(regions[i,1]/regions[i,2])];np.testing.assert_allclose(values,[g['volume_fraction'],g['fraction_squared_error'],g['local_endpoint_relative_l2']],rtol=1e-10,atol=1e-12)
        assert int(np.count_nonzero(groups==i))==g['node_count'];outgroups.append(values)
    with np.load(ROOT/'sample.npz',allow_pickle=False) as f:s=f['fields_source'][:,:,:3];steps=f['source_steps']
    assert s.shape==(201,2048,3) and np.isfinite(s).all();norm=float(np.sqrt(np.sum(s[0]*s[0])));cycle=float(np.sqrt(np.mean(np.sum(s*s,axis=(1,2)))))
    rows=[]
    for i in range(180,201):
        diff=float(np.sqrt(np.sum((s[i]-s[0])**2)));rows.append((int(steps[i]),diff/norm,diff/cycle))
    for row,expected in zip(rows,r['sample_phase_exploration']['one_sided_candidates'],strict=True):
        assert row[0]==expected['source_step'];np.testing.assert_allclose(row[1:],[expected['difference_over_initial_norm'],expected['difference_over_cycle_rms']],rtol=1e-12,atol=1e-14)
    best=min(rows,key=lambda x:x[1]);assert best[0]==r['sample_phase_exploration']['best']['source_step']
    with np.load(ROOT/'boundary_diagnostics.npz',allow_pickle=False) as f:flow=f['outward_flow_source'];pressure=f['mean_pressure_source']
    inletidx=next(i for i,x in enumerate(prep['ports']) if x['is_inlet']);outlet=np.delete(pressure,inletidx,axis=1);base=outlet[0];end=outlet[-1];a=base-base.mean();b=end-end.mean();calc_boundary=[abs(flow[-1,inletidx]-flow[0,inletidx])/np.sqrt(np.mean(flow[:,inletidx]**2)),np.linalg.norm(end-base)/np.linalg.norm(base),np.linalg.norm(b-a)/np.linalg.norm(a),end.mean()-base.mean()];expected=r['boundary_conditions'];np.testing.assert_allclose(calc_boundary,[expected['inlet_endpoint_difference_over_cycle_rms'],expected['outlet_pressure_endpoint_relative_l2'],expected['outlet_pressure_mean_free_endpoint_relative_l2'],expected['outlet_mean_pressure_shift_source']],rtol=1e-11,atol=1e-12)
    result={'schema':'coronary-cycle-mismatch-audit-v1','passed':True,'diagnostic_sha256':sha(REPORT),'audit_script_sha256':sha(__file__),'input_sha256':r['input_sha256'],'independent_full_volume':{k:float(v) for k,v in calc.items()},'geometric_quartiles':outgroups,'best_sample_phase_step':best[0],'best_sample_difference_over_initial':best[1],'boundary_conditions':calc_boundary,'scientific_gates_remain_failed':r['unchanged_failed_gates'],'physical_units_verified':False,'timestamps_verified':False,'clinical_validation':False,'reserved_evaluation_loaded':False,'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    with (OUT/'audit.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    with Path('docs/evidence/coronary-cycle-mismatch-audit.json').open('xb') as f:f.write((OUT/'audit.json').read_bytes())
    print(json.dumps({'passed':True,'fitted_scale':float(alpha),'fit_residual':float(calc['fit_residual_relative_l2']),'best_sample_step':best[0],'wall_seconds':result['wall_seconds'],'peak_rss_kib':result['peak_rss_kib']}))
if __name__=='__main__':main()
