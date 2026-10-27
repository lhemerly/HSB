#!/usr/bin/env python3
"""Compare saved fields and discrete source topology on common interior cells."""
import hashlib,json,math,resource,shutil,time
from pathlib import Path
import numpy as np
from audit_fractional_angle_holdout import exact,flux,H,L,RHO,G,T
from audit_sparse_pressure_vulkan import field

ROOT=Path(__file__).resolve().parents[1];DATA=ROOT/'data/direct-flow-validation';BASE=DATA/'pressure-cap-wall-phase-v1';OUT=DATA/'pressure-wall-phase-fields-v1';AUDIT=DATA/'pressure-cap-wall-phase-audit-v1/audit.json'
def sha(path):
 h=hashlib.sha256()
 with path.open('rb') as f:
  for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
 return h.hexdigest()

def load_case(name,run):
 p=BASE/name; row=run['runs'][name]
 for file,digest in row['outputs'].items():assert sha(p/file)==digest
 assert sha(BASE/(name+'.stdout'))==row['stdout_sha256'] and sha(BASE/(name+'.stderr'))==row['stderr_sha256']
 r=json.loads((p/'report.json').read_text());idx=np.fromfile(p/'indices.u32','<u4');orig=np.fromfile(p/'original.u8','u1');src=np.fromfile(p/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(p/'nodes.u32','<u4').reshape(-1,3);g=np.fromfile(p/'final.f32','<f4').reshape(-1,19);saved=np.fromfile(p/'fields.f64','<f8').reshape(-1,4);rho,velocity=field(g,r)
 error=float(np.max(abs(saved-np.column_stack((rho,velocity)))));assert error<=1e-9 and len(idx)==len(g)==len(saved) and np.array_equal(idx,np.unique(idx))
 return {'report':r,'idx':idx,'orig':orig,'src':src,'nodes':nodes,'rho':rho,'velocity':velocity,'field_reconstruction_max':error}

def cell_positions(case,dense):
 pos=np.searchsorted(case['idx'],dense);assert np.array_equal(case['idx'][pos],dense);return pos

def source_changes(a,b,dense):
 ai=cell_positions(a,dense);bi=cell_positions(b,dense);sa=a['src'][ai];sb=b['src'][bi]
 changed=(a['idx'][sa//19]!=b['idx'][sb//19]) | (sa%19!=sb%19)
 nx=a['report']['dimensions'][0];x=dense%nx;distance=np.minimum(x-x.min(),x.max()-x);affected=changed.any(axis=1)
 layers={str(int(d)):int(np.count_nonzero(affected&(distance==d))) for d in np.unique(distance[affected])}
 na={tuple(map(int,v)) for v in a['nodes']};nb={tuple(map(int,v)) for v in b['nodes']}
 return {'changed_link_count':int(changed.sum()),'affected_cell_count':int(affected.sum()),'affected_cells_by_distance_from_end':layers,'nodes_only_unshifted':len(na-nb),'nodes_only_shifted':len(nb-na),'nodes_shared':len(na&nb)}

def main():
 OUT.mkdir();start=time.monotonic();files=['docs/pressure-wall-phase-field-comparison-plan.md','scripts/analyze_pressure_wall_phase_fields.py','scripts/audit_fractional_angle_holdout.py','scripts/run_fractional_angle_holdout.py','scripts/audit_sparse_pressure_vulkan.py','scripts/audit_sparse_pressure_replay.py'];sources={}
 for name in files:
  dst=OUT/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);sources[name]=sha(dst)
 run=json.loads((BASE/'run.json').read_text());audit=json.loads(AUDIT.read_text());assert audit['status']=='failed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(BASE/'run.json') and len(run['runs'])==24
 assert sha(BASE/'pressure_cap_wall_phase')==run['binary_sha256']
 for name,digest in run['source_sha256'].items():assert sha(BASE/'sources'/name)==digest
 cases={name:load_case(name,run) for name in run['runs']}
 reference_cache={}; rows=[]; topology={}; histories={}
 for cap in ('x0','x17'):
  for backend in ('cpu','vulkan'):
   for factor in (1,2,4):
    key0=f'{cap}_y0-{factor}x-{backend}';key1=f'{cap}_ym23-{factor}x-{backend}';a=cases[key0];b=cases[key1];r=a['report'];assert np.array_equal(a['orig'],b['orig']) and r['phase_x_h']==b['report']['phase_x_h'] and r['phase_y_h']==0 and b['report']['phase_y_h']==-.23 and r['timestep_s']==b['report']['timestep_s']
    nx,ny,_=r['dimensions'];h=r['spacing_m'];dense=np.flatnonzero(a['orig']).astype('u4');xx=(dense%nx+.5-nx/2+r['phase_x_h'])*h+L/2;selected=(xx>=.25*L)&(xx<=.75*L);central=dense[selected];x=xx[selected];pa=cell_positions(a,central);pb=cell_positions(b,central)
    if cap not in reference_cache:
     yy=(central//nx%ny+.5-ny/2)*h+H/2;reference_cache[cap]=(exact(yy,T),exact(yy-.23*h,T),G*(L/2-x))
    ref0,ref1,refp=reference_cache[cap];n0=np.linalg.norm(ref0);n1=np.linalg.norm(ref1);pnorm=np.linalg.norm(refp);va=a['velocity'][pa];vb=b['velocity'][pb]
    errors={'unshifted_field_unshifted_reference':float(np.linalg.norm(va[:,0]-ref0)/n0),'unshifted_field_shifted_reference':float(np.linalg.norm(va[:,0]-ref1)/n1),'shifted_field_unshifted_reference':float(np.linalg.norm(vb[:,0]-ref0)/n0),'shifted_field_shifted_reference':float(np.linalg.norm(vb[:,0]-ref1)/n1)}
    assert abs(errors['unshifted_field_unshifted_reference']-audit['results'][key0]['velocity_error'])<=1e-12 and abs(errors['shifted_field_shifted_reference']-audit['results'][key1]['velocity_error'])<=1e-12
    du=va-vb;udiff=float(np.linalg.norm(du)/n0);scalar=math.sqrt(math.fsum(float(z)*float(z) for z in du.ravel()))/n0;assert abs(scalar-udiff)<=1e-12
    pressure_scale=(h/r['timestep_s'])**2/3;pdiff=float(np.linalg.norm((a['rho'][pa]-b['rho'][pb])*pressure_scale)/pnorm)
    def flows(case):
     rr=case['report'];e=rr['full']['exchanges'][-1];scale=RHO*rr['timestep_s']*4*h;return [-e['ports'][0]['outward_mass_kg']/scale,e['ports'][1]['outward_mass_kg']/scale]
    qa=flows(a);qb=flows(b);fd=[float(abs(x-y)/flux(T)) for x,y in zip(qa,qb)]
    rows.append({'cap_phase':cap,'factor':factor,'backend':backend,'central_cells':len(central),'velocity_difference_common_reference_norm':udiff,'pressure_difference_common_reference_norm':pdiff,'port_flow_difference_reference_norm':fd,'reference_profile_difference_common_norm':float(np.linalg.norm(ref0-ref1)/n0),'reference_norm_ratio_shifted_to_unshifted':float(n1/n0),'velocity_errors':errors,'field_reconstruction_max':max(a['field_reconstruction_max'],b['field_reconstruction_max'])})
    histories[(cap,backend,factor)]=(va,vb,n0,n1)
    if factor==1 and backend=='cpu':topology[cap]=source_changes(a,b,dense)
 sensitivity={}
 for cap in ('x0','x17'):
  for backend in ('cpu','vulkan'):
   a,b,c=[histories[(cap,backend,i)] for i in (1,2,4)];norm=a[2]
   sensitivity[f'{cap}-{backend}']={'unshifted_1x_2x_common_norm':float(np.linalg.norm(a[0]-b[0])/norm),'unshifted_2x_4x_common_norm':float(np.linalg.norm(b[0]-c[0])/norm),'shifted_1x_2x_common_norm':float(np.linalg.norm(a[1]-b[1])/norm),'shifted_2x_4x_common_norm':float(np.linalg.norm(b[1]-c[1])/norm)}
 result={'schema':'pressure-wall-phase-fields-v1','input_run_sha256':sha(BASE/'run.json'),'input_audit_sha256':sha(AUDIT),'source_sha256':sources,'rows':rows,'topology':topology,'sensitivity_common_normalization':sensitivity,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False,'integrity_passed':True}
 (OUT/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'integrity_passed':True,'wall_s':result['wall_s'],'rows':len(rows),'topology':topology,'sensitivity':sensitivity}))
if __name__=='__main__':main()
