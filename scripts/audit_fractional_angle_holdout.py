#!/usr/bin/env python3
"""Independent fixture, population, ledger, reference and parity audit."""
import json,resource,time
from collections import defaultdict,Counter
import numpy as np
from audit_sparse_pressure_vulkan import C,W,field,f64_step,multi_ledger,topology
from run_fractional_angle_holdout import OUT as RUN,ROOT,sha
DEST=ROOT/'data/direct-flow-validation/fractional-angle-holdout-audit-v1';H=.004;L=4*H;RHO=1060.;MU=.004;G=100.;T=.2
def exact(r,t):
 r=np.asarray(r); k=np.arange(1,4000,2,dtype=float);steady=G*r*(H-r)/(2*MU);fourier=(np.sin(np.outer(r/H,k)*np.pi)*(np.exp(-(MU/RHO)*(k*np.pi/H)**2*t)/k**3)).sum(axis=1);return steady-4*G*H**2/(MU*np.pi**3)*fourier
def flux(t):
 k=np.arange(1,4000,2,dtype=float);return G*H**3/(12*MU)-8*G*H**3/(MU*np.pi**4)*np.sum(np.exp(-(MU/RHO)*(k*np.pi/H)**2*t)/k**4)
def geometric_reference(r):
 dims=r['dimensions'];nx,ny,nz=dims;h=r['spacing_m'];c=r['cos'];s=r['sin'];count=nx*ny*nz;idx=np.arange(count);ix=idx%nx;iy=idx//nx%ny;iz=idx//(nx*ny);x=(ix+.5-nx/2+.17)*h;y=(iy+.5-ny/2-.23)*h;ss=x*c+y*s+L/2;rr=-x*s+y*c+H/2;original=(ss>0)&(ss<L)&(rr>0)&(rr<H);groups=defaultdict(list)
 for i in np.flatnonzero(original):
  for q in range(1,19):
   dx,dy,dz=C[q];xx=int(ix[i]+dx);yy=int(iy[i]+dy);assert 0<=xx<nx and 0<=yy<ny;j=((int(iz[i]+dz)%nz)*ny+yy)*nx+xx
   if original[j]:continue
   # Directional parametric intersection, using the two channel coordinates.
   ds=h*(int(dx)*c+int(dy)*s);dr=h*(-int(dx)*s+int(dy)*c);ts=[]
   if ds<0 and ss[i]+ds<=0:ts.append((-ss[i]/ds,1))
   if ds>0 and ss[i]+ds>=L:ts.append(((L-ss[i])/ds,2))
   if dr<0 and rr[i]+dr<=0:ts.append((-rr[i]/dr,0))
   if dr>0 and rr[i]+dr>=H:ts.append(((H-rr[i])/dr,0))
   ts.sort();label=3 if not ts or len(ts)>1 and abs(ts[0][0]-ts[1][0])<=1e-10 else ts[0][1];groups[j].append((int(i),q,label))
 nodes=[];reasons=Counter()
 for j,incident in sorted(groups.items()):
  ports={label for _,_,label in incident if label in (1,2)}
  if not ports:continue
  axes=[(i,q) for i,q,_ in incident if np.abs(C[q]).sum()==1]
  diagonals=[(i,q) for i,q,_ in incident if abs(C[q,0])==1 and abs(C[q,1])==1 and C[q,2]==0]
  reason='multiple_ports' if len(ports)!=1 else 'mixed_or_ambiguous' if any(label not in ports for _,_,label in incident) else 'no_supported_neighbor' if not axes and not diagonals else 'admitted_diagonal' if not axes else 'admitted_multi_axis' if len(axes)>1 else 'admitted';reasons[reason]+=1
  if reason in ('admitted','admitted_multi_axis','admitted_diagonal'):
   options=axes if axes else diagonals
   chosen=min(options,key=lambda v:(-abs(float(C[v[1],0])*c+float(C[v[1],1])*s)/float(np.linalg.norm(C[v[1]])),v[0]));nodes.append((j,chosen[0],next(iter(ports))))
 mask=original.copy();mask[[x[0] for x in nodes]]=True;return original,mask,np.array(nodes,dtype='u4').reshape(-1,3),dict(reasons),ss,rr

def main():
 DEST.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());assert len(run['runs'])==12
 BASE=ROOT/'data/direct-flow-validation/oblique-fractional-channel-v1';oldrun=json.loads((BASE/'run.json').read_text());old_audit_path=ROOT/'data/direct-flow-validation/oblique-fractional-channel-audit-v1/audit.json';old_audit=json.loads(old_audit_path.read_text());assert old_audit['status']=='passed' and old_audit['audit_integrity']=='passed' and old_audit['run_sha256']==sha(BASE/'run.json')==run['baseline_run_sha256'] and sha(old_audit_path)==run['baseline_audit_sha256']
 for name,row in oldrun['runs'].items():
  for p,h in row['outputs'].items():assert sha(BASE/name/p)==h
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 assert sha(RUN/'fractional_angle_holdout')==run['binary_sha256']
 grid=np.linspace(0,H,10001);uu=exact(grid,T);u0=exact(grid,0);uinf=exact(grid,10000); assert np.max(np.abs(u0))<=1e-7*np.max(uinf) and np.allclose(uinf,G*grid*(H-grid)/(2*MU),rtol=1e-12,atol=1e-16) and abs(np.trapezoid(uu,grid)-flux(T))/flux(T)<=1e-7
 results={};groups={}; numerical={};failed_runs={}
 for name,row in run['runs'].items():
  for p,h in row['outputs'].items():assert sha(RUN/name/p)==h
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  if row['exit_code']!=0 or row['timeout'] or row['rss_exceeded'] or row['vram_headroom_exceeded']:
   failed_runs[name]={'exit_code':row['exit_code'],'stderr':(RUN/(name+'.stderr')).read_text()[:2000]};continue
  assert row['peak_rss_kib']<=2*1024*1024 and row['wall_seconds']<=180
  if row['backend']=='vulkan':assert row['vram_samples']>0 and row['minimum_headroom_bytes']>=1024**3
  p=RUN/name;r=json.loads((p/'report.json').read_text()); key=r['n']; assert r['orientation']=='holdout' and r['policy'] in ('uniform','fractional') and r['phase_x_h']==.17 and r['phase_y_h']==-.23 and r['backend']==row['backend'] and r['n'] in (8,16,32) and r['steps']=={8:91,16:363,32:1450}[r['n']] and r['spacing_m']==H/r['n'] and r['timestep_s']==T/r['steps'] and r['density_kg_m3']==RHO and r['viscosity_pa_s']==MU and r['length_m']==L and r['width_m']==H and r['pressure_pa']==[G*L/2,-G*L/2] and r['ports']==[1,2] and r['cos']==3/np.sqrt(13.) and r['sin']==2/np.sqrt(13.);orig=np.fromfile(p/'original.u8','u1');mask=np.fromfile(p/'mask.u8','u1');idx=np.fromfile(p/'indices.u32','<u4');sources=np.fromfile(p/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(p/'nodes.u32','<u4').reshape(-1,3);initial=np.fromfile(p/'initial.f32','<f4').reshape(-1,19);one=np.fromfile(p/'one.f32','<f4').reshape(-1,19);two=np.fromfile(p/'two.f32','<f4').reshape(-1,19);final=np.fromfile(p/'final.f32','<f4').reshape(-1,19)
  if key not in groups:groups[key]=geometric_reference(r)
  exorig,exmask,exnodes,reasons,ss,rr=groups[key];assert np.array_equal(orig,exorig) and np.array_equal(mask,exmask) and np.array_equal(nodes,exnodes) and r['candidate_reasons']==reasons;topology(mask,idx,sources,np.array(r['dimensions']));assert np.isfinite(final).all()
  fractions=np.fromfile(p/'fractions.f64','<f8').reshape(-1,2);cap=np.where(nodes[:,2]==1,0.,L);alpha=(cap-ss[nodes[:,1]])/(ss[nodes[:,0]]-ss[nodes[:,1]]);assert fractions.shape==(len(nodes),2) and np.all((alpha>0)&(alpha<=1)) and np.allclose(fractions[:,0],alpha,rtol=0,atol=1e-12) and np.allclose(fractions[:,1],np.maximum(alpha,.25) if r['policy']=='fractional' else np.ones(len(alpha)),rtol=0,atol=1e-12) and r['below_floor_nodes']==int(np.count_nonzero(alpha<.25)) and r['clamped_nodes']==(int(np.count_nonzero(alpha<.25)) if r['policy']=='fractional' else 0) and abs(r['minimum_true_fraction']-alpha.min())<=1e-12
  scale=RHO*(r['spacing_m']/r['timestep_s'])**2/3;delta=(G*(L/2-ss[idx])/scale).astype('f4'); seed=delta[:,None]*W.astype('f4')[None,:]; assert np.max(np.abs(initial-seed))<=1e-10; initial_rho,initial_velocity=field(initial,r); assert np.max(np.abs(initial_velocity))<=1e-10 and np.max(np.abs((initial_rho-RHO)*(r['spacing_m']/r['timestep_s'])**2/3-G*(L/2-ss[idx])))<=1e-4
  unmodified=f64_step(initial,sources,nodes,idx,r['ports'],r['pressure_pa'],r); inverse={int(v):k for k,v in enumerate(idx)};inside=np.array([inverse[int(x)] for x in nodes[:,1]]);offset=float(np.float32(W.sum()-1.));adjacent_delta=offset+unmodified[inside].sum(axis=1);port_target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];eff=fractions[:,1].astype('f4').astype('f8');adjusted=np.where(eff==1,port_target,adjacent_delta+(port_target-adjacent_delta)/eff);unique=nodes.copy();unique[:,2]=np.arange(1,len(nodes)+1);reference=f64_step(initial,sources,unique,idx,unique[:,2].tolist(),(adjusted*scale).tolist(),r);firsterr=float(np.max(np.abs(one-reference)));assert firsterr<=2e-7
  density_first,_=field(one,r);ghost=np.array([inverse[int(x)] for x in nodes[:,0]]);pghost=(density_first[ghost]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3.;pinterior=(density_first[inside]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3.;interpolated=pinterior+(pghost-pinterior)*eff;target=np.asarray(r['pressure_pa'])[nodes[:,2]-1];assert np.max(abs(interpolated-target))<=1e-4
  transfers,collision,resid=multi_ledger(one,two,sources,nodes,idx,r);reported=r['two']['exchanges'][0];mass=r['two']['initial_interior_mass_kg'];assert [z['port_id'] for z in reported['ports']]==r['ports'];assert all(abs(z['outward_mass_kg']-v)<=1e-11 for z,v in zip(reported['ports'],transfers)) and abs(reported['collision_mass_change_kg']-collision)<=1e-11 and abs(resid)/mass<=1e-8
  rho,velocity=field(final,r);saved=np.fromfile(p/'fields.f64','<f8').reshape(-1,4);assert np.max(np.abs(saved-np.column_stack((rho,velocity))))<=1e-9
  selected=exorig[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);assert selected.any();target=exact(rr[idx][selected],T);v=velocity[selected];axial=v[:,0]*r['cos']+v[:,1]*r['sin'];transverse=-v[:,0]*r['sin']+v[:,1]*r['cos'];refp=G*(L/2-ss[idx][selected]);predp=(rho[selected]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3.;norm=np.linalg.norm(target);vel=float(np.linalg.norm(axial-target)/norm);pressure=float(np.linalg.norm(predp-refp)/np.linalg.norm(refp));cross=float(np.linalg.norm(transverse)/norm);last=r['full']['exchanges'][-1];rates=[-last['ports'][0]['outward_mass_kg']/(RHO*r['timestep_s']*4*r['spacing_m']),last['ports'][1]['outward_mass_kg']/(RHO*r['timestep_s']*4*r['spacing_m'])];flowerr=[float(abs(x-flux(T))/flux(T)) for x in rates];ledger=abs(r['full']['mass_balance_residual_kg'])/r['full']['initial_interior_mass_kg'];numeric={'velocity_error':vel,'pressure_error':pressure,'transverse_fraction':cross,'port_flow_errors':flowerr,'reference_flux_per_span_m2_s':float(flux(T)),'port_flux_per_span_m2_s':rates,'ledger_residual_fraction':ledger,'maximum_mach':r['full']['maximum_mach'],'one_step_f64_max':firsterr,'candidate_reasons':reasons,'node_count':len(nodes),'clamped_nodes':r['clamped_nodes'],'minimum_true_fraction':r['minimum_true_fraction'],'interior_sample_count':int(selected.sum())};results[name]=numeric;numerical[name]=(r,one,two,final)
  if r['backend']=='vulkan':assert r['identity']['backend']=='Vulkan' and r['full']['gpu']['allocated_buffer_bytes']<=128*1024**2
 parity={}
 for orientation in ('uniform','fractional'):
  for n in (8,16,32):
   a=f'{orientation}-{n}-cpu';b=f'{orientation}-{n}-vulkan'
   if a not in numerical or b not in numerical:parity[f'{orientation}-{n}']={'passed':False,'missing':True};continue
   rc,*ac=numerical[a];rg,*ag=numerical[b];pop=max(float(np.max(abs(x.astype('f8')-y.astype('f8')))) for x,y in zip(ac,ag));dc,vc=field(ac[-1],rc);dg,vg=field(ag[-1],rg);ve=float(np.max(abs(vc-vg)));pe=float(np.max(abs(dc-dg))*(rc['spacing_m']/rc['timestep_s'])**2/3);diff=0.
   for x,y in zip(rc['full']['exchanges'],rg['full']['exchanges']):diff=max(diff,abs(x['collision_mass_change_kg']-y['collision_mass_change_kg']),*(abs(u['outward_mass_kg']-v['outward_mass_kg']) for u,v in zip(x['ports'],y['ports'])))
   parity[f'{orientation}-{n}']={'population_max':pop,'velocity_max_m_s':ve,'pressure_max_pa':pe,'ledger_max_kg':diff,'passed':bool(pop<=2e-7 and ve<=1e-4 and pe<=.001 and diff<=1e-11)}
 physics={}
 for ori in ('uniform','fractional'):
  for backend in ('cpu','vulkan'):
   keys=[f'{ori}-{n}-{backend}' for n in (8,16,32)]
   if any(k not in results for k in keys):physics[f'{ori}-{backend}']={'passed':False,'missing':True};continue
   coarse,mid,fine=[results[k] for k in keys];checks={'fine_velocity':fine['velocity_error']<=.05,'fine_pressure':fine['pressure_error']<=.1,'fine_port_flows':max(fine['port_flow_errors'])<=.1,'fine_transverse':fine['transverse_fraction']<=.01,'velocity_refinement':coarse['velocity_error']>mid['velocity_error']>fine['velocity_error'] and coarse['velocity_error']/mid['velocity_error']>=1.25 and mid['velocity_error']/fine['velocity_error']>=1.25,'pressure_refinement':coarse['pressure_error']>mid['pressure_error']>fine['pressure_error'],'mass_and_mach':all(x['ledger_residual_fraction']<=1e-8 and x['maximum_mach']<=.15 for x in (coarse,mid,fine))};physics[f'{ori}-{backend}']={'checks':checks,'passed':all(checks.values())}
 comparison={};improvement={}
 for n in (8,16,32):
  for backend in ('cpu','vulkan'):
   key=f'fractional-{n}-{backend}';control=f'uniform-{n}-{backend}'
   if key not in results or control not in results:continue
   for file in ('original.u8','mask.u8','nodes.u32','indices.u32','sources.u32','initial.f32'):assert sha(RUN/key/file)==sha(RUN/control/file)
   new=results[key];old=results[control];comparison[f'{n}-{backend}']={'velocity_change':new['velocity_error']-old['velocity_error'],'pressure_change':new['pressure_error']-old['pressure_error'],'worst_flow_change':max(new['port_flow_errors'])-max(old['port_flow_errors'])}
 for backend in ('cpu','vulkan'):
  key=f'fractional-32-{backend}';control=f'uniform-32-{backend}'
  if key not in results or control not in results:improvement[backend]={'passed':False,'missing':True};continue
  new=results[key];old=results[control];checks={'velocity_no_worse':new['velocity_error']<=old['velocity_error'],'worst_flow_no_worse':max(new['port_flow_errors'])<=max(old['port_flow_errors'])};improvement[backend]={'checks':checks,'passed':all(checks.values())}
 elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file());assert elapsed<=180 and rss<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800
 passed=not failed_runs and all(physics[f'fractional-{backend}']['passed'] for backend in ('cpu','vulkan')) and all(x['passed'] for x in parity.values()) and all(x['passed'] for x in improvement.values());out={'status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(__file__),'reference_flux_per_span_m2_s':float(flux(T)),'results':results,'physics_gates':physics,'cpu_vulkan_gates':parity,'improvement_gates':improvement,'baseline_comparison':comparison,'failed_runs':failed_runs,'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':size,'scope':'Independent synthetic angle and phase, joint space/time refinement; not an independent patient, anatomy or clinical validation.'};(DEST/'audit.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps({'status':out['status'],'physics_gates':physics,'cpu_vulkan_gates':parity,'improvement_gates':improvement,'baseline_comparison':comparison,'failed_runs':failed_runs},indent=2));return passed
if __name__=='__main__':raise SystemExit(0 if main() else 2)
