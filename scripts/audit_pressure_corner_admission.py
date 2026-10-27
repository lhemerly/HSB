#!/usr/bin/env python3
"""Source-level corner admission and saved-topology numerical comparison."""
import gzip,hashlib,json,resource,shutil,time
from pathlib import Path
import numpy as np
from audit_fractional_angle_holdout import exact,flux,H,L,RHO,T
from audit_sparse_pressure_vulkan import C,O,field,topology

ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';PHASE=DATA/'pressure-cap-wall-phase-v1';PHASE_AUDIT=DATA/'pressure-cap-wall-phase-audit-v1/audit.json';F64=DATA/'pressure-corner-link-f64-v1';F64_AUDIT=DATA/'pressure-corner-link-f64-audit-v2/audit.json';FIELDS=DATA/'pressure-wall-phase-fields-v1/results.json';LINKS=DATA/'pressure-wall-phase-fields-audit-v1/audit.json';OUT=DATA/'pressure-corner-admission-audit-v1'
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()
def load(p):
 r=json.loads((p/'report.json').read_text());idx=np.fromfile(p/'indices.u32','<u4');src=np.fromfile(p/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(p/'nodes.u32','<u4').reshape(-1,3);frac=np.fromfile(p/'fractions.f64','<f8').reshape(-1,2);mask=np.fromfile(p/'mask.u8','u1');original=np.fromfile(p/'original.u8','u1');seed=np.fromfile(p/'initial.f32','<f4').reshape(-1,19);saved=np.fromfile(p/'fields.f64','<f8').reshape(-1,4);return r,idx,src,nodes,frac,mask,original,seed,saved
def loc(d,nx,ny):return (d%nx,(d//nx)%ny,d//(nx*ny))
def main():
 OUT.mkdir();start=time.monotonic();files=['docs/pressure-corner-admission-audit-plan.md','scripts/audit_pressure_corner_admission.py','crates/hemo-solver-3d/src/voxel/sparse.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure.rs','scripts/audit_fractional_angle_holdout.py','scripts/run_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];sources={}
 for f in files:
  dst=OUT/'sources'/f;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/f,dst);sources[f]=sha(dst)
 run=json.loads((PHASE/'run.json').read_text());audit=json.loads(PHASE_AUDIT.read_text());f64run=json.loads((F64/'run.json').read_text());f64audit=json.loads(F64_AUDIT.read_text());fields=json.loads(FIELDS.read_text());links=json.loads(LINKS.read_text());assert audit['status']=='failed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(PHASE/'run.json') and f64audit['status']=='passed' and f64audit['audit_integrity']=='passed' and f64audit['run_sha256']==sha(F64/'run.json') and fields['integrity_passed'] and fields['input_run_sha256']==sha(PHASE/'run.json') and links['integrity_passed'] and links['run_sha256']==sha(PHASE/'run.json')
 for name,row in run['runs'].items():
  for f,h in row['outputs'].items():assert sha(PHASE/name/f)==h
 for name,row in f64run['cases'].items():
  for f,h in row['outputs'].items():assert sha(F64/name/f)==h
 results={};structure={};comparison={};sensitivity={}
 for cap in ('x0','x17'):
  for factor in (1,2,4):
   for backend in ('cpu','vulkan'):
    a_name=f'{cap}_y0-{factor}x-{backend}';b_name=f'{cap}_ym23-{factor}x-{backend}';a=load(PHASE/a_name);b=load(PHASE/b_name);r,idx,src,nodes,fractions,mask,original,seed,saved=a;rb,idxb,srcb,nodesb,fracb,maskb,origb,seedb,savedb=b;assert np.array_equal(original,origb) and r['phase_x_h']==rb['phase_x_h'] and r['phase_y_h']==0 and rb['phase_y_h']==-.23 and r['dimensions']==rb['dimensions']
    nx,ny,_=r['dimensions'];na={tuple(map(int,x)) for x in nodes};nb={tuple(map(int,x)) for x in nodesb};remove=nb-na;add=na-nb;edited=maskb.copy()
    for d,_,_ in remove:edited[d]=0
    for d,_,_ in add:edited[d]=1
    assert np.array_equal(edited,mask) and len(remove)==(8 if cap=='x0' else 4) and len(add)==(0 if cap=='x0' else 4)
    assert all(not original[d] for d,_,_ in remove|add) and np.array_equal(np.sort(idx),np.flatnonzero(edited));topology(edited,idx,src,np.asarray(r['dimensions']))
    pos={int(d):i for i,d in enumerate(idx)};posb={int(d):i for i,d in enumerate(idxb)};common=np.intersect1d(idx,idxb);assert np.array_equal(seed[[pos[int(i)] for i in common]],seedb[[posb[int(i)] for i in common]])
    fa={tuple(map(int,n)):tuple(v) for n,v in zip(nodes,fractions)};fb={tuple(map(int,n)):tuple(v) for n,v in zip(nodesb,fracb)};assert all(np.allclose(fa[n],fb[n],rtol=0,atol=1e-12) for n in na&nb)
    # Independently reconstruct the saved unshifted seed, including added nodes.
    x=(idx%nx+.5-nx/2+r['phase_x_h'])*r['spacing_m']+L/2;scale=RHO*(r['spacing_m']/r['timestep_s'])**2/3;from audit_sparse_pressure_vulkan import W
    delta=(100*(L/2-x)/scale).astype('f4');assert np.max(abs(seed-delta[:,None]*W.astype('f4')[None,:]))<=1e-10
    # Check the exact node/interior link admission invariant in the saved topology.
    for ghost,interior,_ in na:
     ga=np.array(loc(ghost,nx,ny));ia=np.array(loc(interior,nx,ny));direction=ia-ga;matches=np.flatnonzero(np.all(C==direction,axis=1));assert len(matches)==1 and matches[0]>0;q=int(matches[0]);assert int(src[pos[interior],q])==19*pos[ghost]+q and int(src[pos[ghost],O[q]])==19*pos[interior]+int(O[q])
    if factor==1 and backend=='cpu':
     changed=links['checks'][cap]['changed_links'];required=0;shift_nodes={n[0]:n for n in nb}
     for v in changed:
      cell=(v['cell'][2]*ny+v['cell'][1])*nx+v['cell'][0];p=v['shifted_source'];ghost=(p[2]*ny+p[1])*nx+p[0]
      if ghost in shift_nodes and shift_nodes[ghost][1]==cell:required+=1
     structure[cap]={'removed_shifted_nodes':len(remove),'added_unshifted_nodes':len(add),'shared_nodes':len(na&nb),'changed_links':len(changed),'shifted_links_required_for_pressure_node':required,'all_original_cells_identical':True,'edited_mask_and_node_set_match_saved_unshifted':True}
    row=next(z for z in fields['rows'] if z['cap_phase']==cap and z['factor']==factor and z['backend']==backend);prev=audit['results'][a_name];ratio=row['reference_norm_ratio_shifted_to_unshifted'];vel=row['velocity_errors']['unshifted_field_shifted_reference'];trans=prev['transverse_fraction']/ratio;checks={'velocity':vel<=.05,'pressure':prev['pressure_error']<=.1,'port_flow':max(prev['flow_errors'])<=.1,'transverse':trans<=.01,'mass':prev['mass_residual']<=1e-8,'mach':prev['mach']<=.15};results[f'{cap}-{factor}x-{backend}']={'shifted_reference_velocity_error':vel,'pressure_error':prev['pressure_error'],'port_flow_errors':prev['flow_errors'],'transverse_fraction':trans,'checks':checks,'passed':all(checks.values())}
    if cap=='x0':
     with gzip.open(F64/f'{factor}x-rerouted/final.f64.gz','rb') as f:final=np.frombuffer(f.read(),dtype='<f8').reshape(-1,19)
     with gzip.open(F64/f'{factor}x-rerouted/ledger.f64.gz','rb') as f:ledger=np.frombuffer(f.read(),dtype='<f8').reshape(-1,3)
     rho,v=field(final,rb);dense=np.flatnonzero(original);xx=(dense%nx+.5-nx/2+r['phase_x_h'])*r['spacing_m']+L/2;chosen=dense[(xx>=.25*L)&(xx<=.75*L)];pa=np.array([pos[int(d)] for d in chosen]);pb=np.array([posb[int(d)] for d in chosen]);yy=((chosen//nx)%ny+.5-ny/2-.23)*r['spacing_m']+H/2;refv=exact(yy,T);unorm=np.linalg.norm(refv);refp=100*(L/2-((chosen%nx+.5-nx/2+r['phase_x_h'])*r['spacing_m']+L/2));pnorm=np.linalg.norm(refp-refp.mean());dv=float(np.linalg.norm(v[pb]-saved[pa,1:])/unorm);dp=(rho[pb]-saved[pa,0])*(r['spacing_m']/r['timestep_s'])**2/3;pd=float(np.linalg.norm(dp-dp.mean())/pnorm);last=r['full']['exchanges'][-1];den=RHO*r['timestep_s']*4*r['spacing_m'];f32=[-last['ports'][0]['outward_mass_kg']/den,last['ports'][1]['outward_mass_kg']/den];f64=[-ledger[-1,0]/den,ledger[-1,1]/den];qdiff=[float(abs(x-y)/flux(T)) for x,y in zip(f32,f64)];comparison[f'{factor}x-{backend}']={'velocity_difference':dv,'mean_free_pressure_difference':pd,'port_flow_differences':qdiff,'passed':bool(dv<=.01 and pd<=.01 and max(qdiff)<=.01)}
  for backend in ('cpu','vulkan'):
   v=fields['sensitivity_common_normalization'][f'{cap}-{backend}'];ratio=next(z for z in fields['rows'] if z['cap_phase']==cap and z['factor']==1 and z['backend']==backend)['reference_norm_ratio_shifted_to_unshifted'];d12=v['unshifted_1x_2x_common_norm']/ratio;d24=v['unshifted_2x_4x_common_norm']/ratio;sensitivity[f'{cap}-{backend}']={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
 passed=all(v['passed'] for v in results.values()) and all(v['passed'] for v in comparison.values()) and all(v['passed'] for v in sensitivity.values()) and all(v['passed'] for v in audit['parity'].values())
 out={'schema':'pressure-corner-admission-audit-v1','source_sha256':sources,'phase_run_sha256':sha(PHASE/'run.json'),'phase_audit_sha256':sha(PHASE_AUDIT),'f64_run_sha256':sha(F64/'run.json'),'f64_audit_sha256':sha(F64_AUDIT),'field_analysis_sha256':sha(FIELDS),'link_audit_sha256':sha(LINKS),'structure':structure,'results':results,'f64_f32_comparison':comparison,'sensitivity':sensitivity,'status':'passed' if passed else 'failed','audit_integrity':'passed','wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (OUT/'audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':out['status'],'structure':structure,'comparison':comparison,'sensitivity':sensitivity}))
if __name__=='__main__':main()
