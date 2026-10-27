#!/usr/bin/env python3
"""Independent reconstruction and gates for aligned cap/wall phase study."""
import json,resource,time
from collections import defaultdict,Counter
import numpy as np
from audit_fractional_angle_holdout import exact,flux,H,L,RHO,MU,G,T
from audit_sparse_pressure_vulkan import C,W,field,f64_step,multi_ledger,topology
from run_pressure_cap_wall_phase import ROOT,DATA,OUT as RUN,sha
DEST=DATA/'pressure-cap-wall-phase-audit-v1'
PHASES={'x0_y0':(0.,0.),'x17_y0':(.17,0.),'x0_ym23':(0.,-.23),'x17_ym23':(.17,-.23)}

def geometry(r):
 nx,ny,nz=r['dimensions'];h=r['spacing_m'];px=r['phase_x_h'];py=r['phase_y_h'];idx=np.arange(nx*ny*nz);ix=idx%nx;iy=idx//nx%ny;iz=idx//(nx*ny)
 x=(ix+.5-nx/2+px)*h+L/2;y=(iy+.5-ny/2+py)*h+H/2;original=(x>0)&(x<L)&(y>0)&(y<H);groups=defaultdict(list)
 for i in np.flatnonzero(original):
  for q in range(1,19):
   dx,dy,dz=C[q];xx=int(ix[i]+dx);yy=int(iy[i]+dy);assert 0<=xx<nx and 0<=yy<ny;j=((int(iz[i]+dz)%nz)*ny+yy)*nx+xx
   if original[j]:continue
   events=[]
   if dx<0 and x[i]+dx*h<=0:events.append((-x[i]/(dx*h),1))
   if dx>0 and x[i]+dx*h>=L:events.append(((L-x[i])/(dx*h),2))
   if dy<0 and y[i]+dy*h<=0:events.append((-y[i]/(dy*h),0))
   if dy>0 and y[i]+dy*h>=H:events.append(((H-y[i])/(dy*h),0))
   events.sort();label=3 if not events or len(events)>1 and abs(events[0][0]-events[1][0])<=1e-10 else events[0][1];groups[j].append((int(i),q,label))
 nodes=[];reasons=Counter()
 for j,incident in sorted(groups.items()):
  ports={v for _,_,v in incident if v in (1,2)}
  if not ports:continue
  axes=[(i,q) for i,q,_ in incident if np.abs(C[q]).sum()==1];diagonal=[(i,q) for i,q,_ in incident if abs(C[q,0])==1 and abs(C[q,1])==1 and C[q,2]==0]
  reason='multiple_ports' if len(ports)!=1 else 'mixed_or_ambiguous' if any(v not in ports for _,_,v in incident) else 'no_supported_neighbor' if not axes and not diagonal else 'admitted_diagonal' if not axes else 'admitted_multi_axis' if len(axes)>1 else 'admitted';reasons[reason]+=1
  if reason in ('admitted','admitted_multi_axis','admitted_diagonal'):
   options=axes if axes else diagonal;chosen=min(options,key=lambda v:(-abs(float(C[v[1],0]))/float(np.linalg.norm(C[v[1]])),v[0]));nodes.append((j,chosen[0],next(iter(ports))))
 mask=original.copy();mask[[v[0] for v in nodes]]=True
 return original,mask,np.array(nodes,dtype='u4').reshape(-1,3),dict(reasons),x,y

def verify_archive(name,audit,expected,run_digest,audit_digest):
 base=DATA/name; ap=DATA/audit/'audit.json'; old=json.loads((base/'run.json').read_text());a=json.loads(ap.read_text())
 assert a['status']==expected and a['audit_integrity']=='passed' and sha(base/'run.json')==a['run_sha256']==run_digest and sha(ap)==audit_digest
 executable='pressure_matched_walls' if name=='pressure-matched-walls-v1' else 'aligned_pressure_timestep_control';assert sha(base/executable)==old['binary_sha256']
 for file,digest in old['source_sha256'].items():assert sha(base/'sources'/file)==digest
 for key,row in old['runs'].items():
  for file,digest in row['outputs'].items():assert sha(base/key/file)==digest
  assert sha(base/(key+'.stdout'))==row['stdout_sha256'] and sha(base/(key+'.stderr'))==row['stderr_sha256']
 return base,old

def main():
 DEST.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());assert len(run['runs'])==24 and sha(RUN/'pressure_cap_wall_phase')==run['binary_sha256']
 for file,h in run['source_sha256'].items():assert sha(RUN/'sources'/file)==sha(ROOT/file)==h
 verify_archive('pressure-matched-walls-v1','pressure-matched-walls-audit-v2','passed',run['prior_run_sha256'],run['prior_audit_sha256'])
 shifted,old=verify_archive('aligned-pressure-timestep-control-v1','aligned-pressure-timestep-control-audit-v2','failed',run['shifted_run_sha256'],run['shifted_audit_sha256'])
 grid=np.linspace(0,H,4001);assert np.max(abs(exact(grid,0)))<=1e-7*np.max(exact(grid,10000)) and abs(np.trapezoid(exact(grid,T),grid)-flux(T))/flux(T)<=1e-6
 results={};states={};geometries={};match={}
 for name,row in run['runs'].items():
  phase=name.split('-')[0];assert phase in PHASES and row['exit_code']==0 and not row['timeout'] and not row['rss_exceeded'] and not row['vram_headroom_exceeded'] and row['free_before_bytes']>=128*1024**2 and row['peak_rss_kib']<=2*1024*1024 and row['wall_s']<=180
  if row['backend']=='vulkan':assert row['minimum_headroom_bytes']>=1024**3
  p=RUN/name
  for file,digest in row['outputs'].items():assert sha(p/file)==digest
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  r=json.loads((p/'report.json').read_text());assert r['schema']=='pressure-cap-wall-phase-v1' and r['orientation']=='aligned' and r['policy']=='fractional' and r['mode']=='legacy' and (r['phase_x_h'],r['phase_y_h'])==PHASES[phase] and r['backend']==row['backend'] and r['n']==16 and r['spacing_m']==H/16 and r['timestep_s']==T/(363*r['time_factor']) and r['steps']==363*r['time_factor'] and r['ports']==[1,2] and r['pressure_pa']==[G*L/2,-G*L/2]
  if row['backend']=='vulkan':assert r['identity']['backend']=='Vulkan' and r['full']['gpu']['allocated_buffer_bytes']<=128*1024**2
  orig=np.fromfile(p/'original.u8','u1');mask=np.fromfile(p/'mask.u8','u1');idx=np.fromfile(p/'indices.u32','<u4');sources=np.fromfile(p/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(p/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(p/'fractions.f64','<f8').reshape(-1,2);initial=np.fromfile(p/'initial.f32','<f4').reshape(-1,19);one=np.fromfile(p/'one.f32','<f4').reshape(-1,19);two=np.fromfile(p/'two.f32','<f4').reshape(-1,19);final=np.fromfile(p/'final.f32','<f4').reshape(-1,19)
  if phase not in geometries:geometries[phase]=geometry(r)
  eo,em,en,reasons,x,y=geometries[phase];assert np.array_equal(orig,eo) and np.array_equal(mask,em) and np.array_equal(nodes,en) and reasons==r['candidate_reasons'];topology(mask,idx,sources,np.array(r['dimensions']))
  cap=np.where(nodes[:,2]==1,0.,L);alpha=(cap-x[nodes[:,1]])/(x[nodes[:,0]]-x[nodes[:,1]]);assert np.all((alpha>0)&(alpha<=1)) and np.allclose(fractions[:,0],alpha,rtol=0,atol=1e-12) and np.allclose(fractions[:,1],np.maximum(alpha,.25),rtol=0,atol=1e-12)
  scale=RHO*(r['spacing_m']/r['timestep_s'])**2/3;delta=(G*(L/2-x[idx])/scale).astype('f4');seed=delta[:,None]*W.astype('f4')[None,:];assert np.max(abs(initial-seed))<=1e-10
  plain=f64_step(initial,sources,nodes,idx,r['ports'],r['pressure_pa'],r);inside=np.searchsorted(idx,nodes[:,1]);assert np.array_equal(idx[inside],nodes[:,1]);adj=float(np.float32(W.sum()-1.))+plain[inside].sum(axis=1);target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];eff=fractions[:,1].astype('f4').astype('f8');adjusted=np.where(eff==1,target,adj+(target-adj)/eff);unique=nodes.copy();unique[:,2]=np.arange(1,len(nodes)+1);ref=f64_step(initial,sources,unique,idx,unique[:,2].tolist(),(adjusted*scale).tolist(),r);first=float(np.max(abs(one-ref)));assert first<=2e-7
  transfer,collision,residual=multi_ledger(one,two,sources,nodes,idx,r);event=r['two']['exchanges'][0];assert all(abs(q['outward_mass_kg']-v)<=1e-11 for q,v in zip(event['ports'],transfer)) and abs(event['collision_mass_change_kg']-collision)<=1e-11 and abs(residual)/r['two']['initial_interior_mass_kg']<=1e-8
  rho,vel=field(final,r);saved=np.fromfile(p/'fields.f64','<f8').reshape(-1,4);assert np.max(abs(saved-np.column_stack((rho,vel))))<=1e-9 and np.isfinite(final).all()
  selected=eo[idx]&(x[idx]>=.25*L)&(x[idx]<=.75*L);refv=exact(y[idx][selected],T);v=vel[selected];norm=np.linalg.norm(refv);refp=G*(L/2-x[idx][selected]);pressure=(rho[selected]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;last=r['full']['exchanges'][-1];rates=[-last['ports'][0]['outward_mass_kg']/(RHO*r['timestep_s']*4*r['spacing_m']),last['ports'][1]['outward_mass_kg']/(RHO*r['timestep_s']*4*r['spacing_m'])]
  ve=float(np.linalg.norm(v[:,0]-refv)/norm);pe=float(np.linalg.norm(pressure-refp)/np.linalg.norm(refp));trans=float(np.linalg.norm(v[:,1:])/norm);flow=[float(abs(q-flux(T))/flux(T)) for q in rates];mass=abs(r['full']['mass_balance_residual_kg'])/r['full']['initial_interior_mass_kg'];mach=r['full']['maximum_mach'];checks={'velocity':ve<=.05,'pressure':pe<=.1,'port_flow':max(flow)<=.1,'transverse':trans<=.01,'mass':mass<=1e-8,'mach':mach<=.15}
  results[name]={'velocity_error':ve,'pressure_error':pe,'flow_errors':flow,'transverse_fraction':trans,'mass_residual':mass,'mach':mach,'first_step_error':first,'node_count':len(nodes),'true_fraction_min':float(alpha.min()),'true_fraction_max':float(alpha.max()),'checks':checks,'passed':all(checks.values())};states[name]=(r,one,two,final,rho,vel,selected,norm)
  if phase=='x17_ym23':
   old_name=f"fractional-16-{r['time_factor']}x-{r['backend']}";o=shifted/old_name
   for f in ('original.u8','mask.u8','nodes.u32','indices.u32','sources.u32','fractions.f64','initial.f32'):assert sha(p/f)==sha(o/f)
   maximum=max(float(np.max(abs(np.fromfile(p/(f+'.f32'),'<f4').astype('f8')-np.fromfile(o/(f+'.f32'),'<f4').astype('f8')))) for f in ('one','two','final'))
   old_report=json.loads((o/'report.json').read_text());old_field=np.fromfile(o/'fields.f64','<f8').reshape(-1,4);old_vel=old_field[:,1:];velocity_difference=float(np.max(abs(vel-old_vel)));pressure_difference=float(np.max(abs(rho-old_field[:,0]))*(r['spacing_m']/r['timestep_s'])**2/3);ledger_difference=0.
   for aa,bb in zip(r['full']['exchanges'],old_report['full']['exchanges']):ledger_difference=max(ledger_difference,abs(aa['collision_mass_change_kg']-bb['collision_mass_change_kg']),*(abs(x['outward_mass_kg']-y['outward_mass_kg']) for x,y in zip(aa['ports'],bb['ports'])))
   match[name]={'max_population_difference':maximum,'max_velocity_difference_m_s':velocity_difference,'max_pressure_difference_pa':pressure_difference,'max_ledger_difference_kg':ledger_difference,'passed':bool(maximum<=2e-7 and velocity_difference<=1e-4 and pressure_difference<=.001 and ledger_difference<=1e-11)}
 parity={};sensitivity={}
 for phase in PHASES:
  for factor in (1,2,4):
   rc,oc,tc,fc,dc,vc,_,_=states[f'{phase}-{factor}x-cpu'];rg,og,tg,fg,dg,vg,_,_=states[f'{phase}-{factor}x-vulkan'];pop=max(float(np.max(abs(a.astype('f8')-b.astype('f8')))) for a,b in ((oc,og),(tc,tg),(fc,fg)));ve=float(np.max(abs(vc-vg)));pe=float(np.max(abs(dc-dg))*(rc['spacing_m']/rc['timestep_s'])**2/3);ledger=0.
   for a,b in zip(rc['full']['exchanges'],rg['full']['exchanges']):ledger=max(ledger,abs(a['collision_mass_change_kg']-b['collision_mass_change_kg']),*(abs(x['outward_mass_kg']-y['outward_mass_kg']) for x,y in zip(a['ports'],b['ports'])))
   parity[f'{phase}-{factor}']={'population_max':pop,'velocity_max_m_s':ve,'pressure_max_pa':pe,'ledger_max_kg':ledger,'passed':bool(pop<=2e-7 and ve<=1e-4 and pe<=.001 and ledger<=1e-11)}
  for backend in ('cpu','vulkan'):
   a,b,c=[states[f'{phase}-{factor}x-{backend}'] for factor in (1,2,4)];sel=a[6];d12=float(np.linalg.norm((a[5]-b[5])[sel])/a[7]);d24=float(np.linalg.norm((b[5]-c[5])[sel])/a[7]);sensitivity[f'{phase}-{backend}']={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
 comparisons={}
 for a,b in [('x0_y0','x17_y0'),('x0_y0','x0_ym23'),('x17_y0','x17_ym23'),('x0_ym23','x17_ym23')]:
  pa=RUN/f'{a}-1x-cpu';pb=RUN/f'{b}-1x-cpu';comparisons[a+'__'+b]={f+'_identical':sha(pa/f)==sha(pb/f) for f in ('original.u8','mask.u8','nodes.u32','indices.u32','sources.u32','fractions.f64','initial.f32')}
 passed=all(x['passed'] for x in results.values()) and all(x['passed'] for x in parity.values()) and all(x['passed'] for x in sensitivity.values()) and all(x['passed'] for x in match.values())
 report={'status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(ROOT/'scripts/audit_pressure_cap_wall_phase.py'),'results':results,'parity':parity,'sensitivity':sensitivity,'shifted_baseline_match':match,'topology_comparisons':comparisons,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':report['status'],'sensitivity':sensitivity,'topology':comparisons}))
if __name__=='__main__':main()
