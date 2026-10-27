#!/usr/bin/env python3
"""Independent exact-cap geometry and balanced-flow audit."""
import gzip,json,resource,sys,time
from pathlib import Path
import numpy as np
from audit_pressure_oblique_convex_velocity import rebuild,independent as cap_step
from audit_pressure_corner_wall_velocity_f64 import component_step
from audit_sparse_pressure_vulkan import field,multi_ledger
from audit_sparse_pressure_replay import C,O,W
from audit_fractional_angle_holdout import geometric_reference,exact,flux,L,H,RHO,G,T
from run_pressure_oblique_blend_diagnostic import ROOT,sha

def read(p,n):
 with gzip.open(p,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,n)

def wall_geometry(idx,src,original,r):
 nx,ny,nz=r['dimensions'];plane=nx*ny;inside=np.flatnonzero(original[idx]);inverse={int(d):i for i,d in enumerate(idx)};rows=[];fallback={'no_wall':0,'cap_first_or_tied':0,'missing_second_fluid':0};h=r['spacing_m']
 for row,i in enumerate(inside):
  cell=int(idx[i]);ix=cell%nx;iy=cell//nx%ny;iz=cell//plane;x=(ix+.5-nx/2+r['phase_x_h'])*h;y=(iy+.5-ny/2+r['phase_y_h'])*h;ax=x*r['cos']+y*r['sin']+L/2;rad=-x*r['sin']+y*r['cos']+H/2;assert 0<ax<L and 0<rad<H
  for q in range(1,19):
   if int(src[i,q])!=int(i)*19+int(O[q]):continue
   dx=-int(C[q,0]);dy=-int(C[q,1]);ds=h*(dx*r['cos']+dy*r['sin']);dr=h*(-dx*r['sin']+dy*r['cos']);hit=None
   if dr<0 and rad+dr<=0:hit=-rad/dr
   elif dr>0 and rad+dr>=H:hit=(H-rad)/dr
   if hit is None:fallback['no_wall']+=1;continue
   assert 0<hit<=1+1e-12
   cap=None
   if ds<0 and ax+ds<=0:cap=-ax/ds
   elif ds>0 and ax+ds>=L:cap=(L-ax)/ds
   if cap is not None and cap<=hit+1e-10:fallback['cap_first_or_tied']+=1;continue
   other=-1
   if hit<.5:
    jx=ix+int(C[q,0]);jy=iy+int(C[q,1]);jz=(iz+int(C[q,2]))%nz;dense=(jz*ny+jy)*nx+jx
    if not (0<=jx<nx and 0<=jy<ny and dense in inverse and original[dense]):fallback['missing_second_fluid']+=1;continue
    other=inverse[dense]
   rows.append((row,int(i),q,float(hit),other,cell))
 return inside,rows,fallback

def bfl_values(old,inside,links):
 values=[]
 for row,cell,q,fraction,other,_ in links:
  a=float(old[cell,int(O[q])]);v=(a/(2*fraction)+(2*fraction-1)*float(old[cell,q])/(2*fraction)) if fraction>=.5 else (2*fraction*a+(1-2*fraction)*float(old[other,int(O[q])]))
  values.append(v)
 return values

def independent_bfl(old,src,nodes,idx,frac,r,select,weight,inside,links,corrected,collision_corrected):
 out=component_step(old,src,nodes,idx,frac,r,np.ones(len(nodes)));values=bfl_values(old,inside,links);bycell={}
 for link,value in zip(links,values):bycell.setdefault(link[1],[]).append((link[2],value))
 offset=float(np.float32(W.sum()-1.));tau=.5+3*(r['viscosity_pa_s']/r['density_kg_m3'])*r['timestep_s']/r['spacing_m']**2;omega=float(np.float32(1/tau));flat=old.ravel()
 for cell in (map(int,inside) if collision_corrected else bycell):
  changes=bycell.get(cell,[])
  g=[float(flat[int(k)]) for k in src[cell]]
  difference=sum(v-g[q] for q,v in changes)
  for q,v in changes:g[q]=v
  if corrected:g[0]-=difference
  delta=offset+sum(g);rho=1+delta;u=[sum(g[q]*int(C[q,k]) for q in range(19))/rho for k in range(3)];speed=sum(x*x for x in u)
  for q in range(19):
   cu=sum(u[k]*int(C[q,k]) for k in range(3));eq=W[q]*(delta+rho*(3*cu+4.5*cu*cu-1.5*speed));out[cell,q]=g[q]-omega*(g[q]-eq)
  if collision_corrected:out[cell,0]-=sum(float(out[cell,q])-g[q] for q in range(19))
 inv={int(d):i for i,d in enumerate(idx)};scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;targets=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1]
 for j,node in enumerate(nodes):
  adj=out[inv[int(node[1])]];d=offset+sum(float(v) for v in adj);u=np.array([sum(float(adj[q])*int(C[q,k]) for q in range(19))/(1+d) for k in range(3)]);ghost=d+(targets[j]-d)/frac[j];desired=np.zeros(3)
  for slot in range(2):
   v=out[select[j,slot]];rho=1+offset+sum(float(x) for x in v)
   for k in range(3):desired[k]+=weight[j,slot]*sum(float(v[q])*int(C[q,k]) for q in range(19))/rho
  for q in range(19):
   ci=sum(u[k]*C[q,k] for k in range(3));cg=sum(desired[k]*C[q,k] for k in range(3));ei=W[q]*(d+(1+d)*(3*ci+4.5*ci*ci-1.5*sum(u*u)));eg=W[q]*(ghost+(1+ghost)*(3*cg+4.5*cg*cg-1.5*sum(desired*desired)));out[inv[int(node[0])],q]=eg+adj[q]-ei
 return out

def wall_mass(old,src,links,values,r):
 delta=sum(v-float(old.ravel()[src[cell,q]]) for (_,cell,q,_,_,_),v in zip(links,values));return delta*r['density_kg_m3']*r['spacing_m']**3

def rest_mass_and_cell_error(old,src,links,values,r,corrected):
 bycell={};flat=old.ravel()
 for (_,cell,q,_,_,_),v in zip(links,values):bycell[cell]=bycell.get(cell,0.)+(v-float(flat[int(src[cell,q])]))
 rest=[];worst=0.
 for cell,delta in bycell.items():
  initial=float(flat[int(src[cell,0])]);after=initial-delta if corrected else initial;change=after-initial;rest.append(change);worst=max(worst,abs(delta+change))
 assert all(int(x)==0 for x in C[0]);return sum(rest)*r['density_kg_m3']*r['spacing_m']**3,worst

def collision_terms(old,src,inside,links,values,r,uncorrected,wall_corrected,collision_corrected):
 stream=old.ravel()[src[inside]].copy();byrow={}
 for (row,_,q,_,_,_),v in zip(links,values):byrow[row]=byrow.get(row,0.)+v-float(stream[row,q]);stream[row,q]=v
 if wall_corrected:
  for row,delta in byrow.items():stream[row,0]-=delta
 raw=[];rest=[];worst=0.
 for row,cell in enumerate(inside):
  delta=sum(float(uncorrected[cell,q])-float(stream[row,q]) for q in range(19));before=float(uncorrected[cell,0]);after=before-delta if collision_corrected else before;change=after-before;raw.append(delta);rest.append(change);worst=max(worst,abs(delta+change))
 scale=r['density_kg_m3']*r['spacing_m']**3;return sum(raw)*scale,sum(rest)*scale,worst

def main():
 root=Path(sys.argv[1]);oldroot=Path(sys.argv[2]);start=time.monotonic();run=json.loads((root/'run.json').read_text());assert len(run['cases'])==8
 for f,h in run['source_sha256'].items():
  assert sha(root/'sources'/f)==h
  if f!='scripts/audit_pressure_oblique_exact_cap.py':assert sha(ROOT/f)==h
 oldrun=json.loads((oldroot/'run.json').read_text());assert sha(oldroot/'run.json')=='babc30e5d78627c9dfa374a41ed0f7a431c608154a673ccc16ac360f902a2d98'
 results={};states={}
 for key,meta in run['cases'].items():
  assert meta['exit_code']==0 and not meta['timeout'] and not meta['rss_exceeded'] and sha(root/(key+'.stdout'))==meta['stdout_sha256'] and sha(root/(key+'.stderr'))==meta['stderr_sha256'];source=ROOT/meta['source']
  for f,h in meta['input_hashes'].items():assert sha(source/f)==h
  r=json.loads((source/'report.json').read_text());idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);frac=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');original=np.fromfile(source/'original.u8','u1');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');case=root/key;rec=json.loads((case/'report.json').read_text());assert rec==json.loads((root/(key+'.stdout')).read_text())
  for f,h in rec['outputs'].items():assert sha(case/f)==h
  per=len(nodes)//4;fractions_saved=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2);eo,_,_,_,ss,_=geometric_reference(r);caps=np.where(nodes[:,2]==1,0.,L);geometric=(caps-ss[nodes[:,1]])/(ss[nodes[:,0]]-ss[nodes[:,1]]);assert np.all((geometric>0)&(geometric<=1)) and np.max(abs(geometric-fractions_saved[:,0]))<=1e-12 and np.max(abs(fractions_saved[:per,0]-rec['true_cap_fractions']))<=1e-12 and rec['cap_below_quarter']==int(np.count_nonzero(geometric[:per]<.25));frac=fractions_saved[:,0] if rec['mode']=='exact' else frac
  select,weight,records=rebuild(idx,nodes,original,r);assert len(rec['stencil'])==per
  for a,b in zip(records[:per],rec['stencil']):assert a['ghost']==b['ghost'] and a['neighbors']==b['neighbors'] and a['candidates']==b['candidates'] and max(abs(x-y) for x,y in zip(a['weights'],b['weights']))<1e-12
  inside,links,fallback=wall_geometry(idx,src,original,r);nxy=r['dimensions'][0]*r['dimensions'][1];plane=[v for v in links if v[5]<nxy];assert len(plane)==len(rec['wall_links']) and all(fallback[k]==4*v for k,v in rec['wall_fallback'].items())
  for a,b in zip(plane,rec['wall_links']):assert a[0]==b['row'] and a[5]==b['cell'] and a[2]==b['q_index'] and abs(a[3]-b['fraction'])<1e-12 and (int(idx[a[4]])%nxy if a[4]>=0 else -1)==b['other']
  first=read(case/'first.f64.gz',19);before=read(case/'before.f64.gz',19);end=read(case/'terminal.f64.gz',19);ledger=read(case/'ledger.f64.gz',8);assert len(end)*4==len(initial) and len(ledger)==rec['steps_completed'];f3=np.tile(first,(4,1));b3=np.tile(before,(4,1));e3=np.tile(end,(4,1))
  wall_corrected=True;collision_corrected=True;fref=independent_bfl(initial,src,nodes,idx,frac,r,select,weight,inside,links,wall_corrected,collision_corrected);lref=independent_bfl(b3,src,nodes,idx,frac,r,select,weight,inside,links,wall_corrected,collision_corrected);values=bfl_values(b3,inside,links);last_raw=wall_mass(b3,src,links,values,r);last_rest,last_cell_error=rest_mass_and_cell_error(b3,src,links,values,r,wall_corrected);lastwall=last_raw+last_rest
  uncorrected=independent_bfl(b3,src,nodes,idx,frac,r,select,weight,inside,links,wall_corrected,False);last_collision_raw,last_collision_rest,last_collision_cell_error=collision_terms(b3,src,inside,links,values,r,uncorrected,wall_corrected,collision_corrected)
  first_values=bfl_values(initial,inside,links);first_wall_raw=wall_mass(initial,src,links,first_values,r);first_wall_rest,first_wall_cell_error=rest_mass_and_cell_error(initial,src,links,first_values,r,wall_corrected);first_uncorrected=independent_bfl(initial,src,nodes,idx,frac,r,select,weight,inside,links,wall_corrected,False);first_collision_raw,first_collision_rest,first_collision_cell_error=collision_terms(initial,src,inside,links,first_values,r,first_uncorrected,wall_corrected,collision_corrected);assert max(abs(first_wall_raw-ledger[0,4]),abs(first_wall_rest-ledger[0,5]),abs(first_collision_raw-ledger[0,6]),abs(first_collision_rest-ledger[0,7]))<=1e-11
  firsterr=float(np.max(abs(fref-f3)));lasterr=float(np.max(abs(lref-e3)));assert max(firsterr,lasterr)<=1e-12
  transfer,coll_and_wall,residual=multi_ledger(b3,e3,src,nodes,idx,r);ledgerr=max(float(np.max(abs(transfer-ledger[-1,:2]))),abs((coll_and_wall-lastwall)-ledger[-1,2]),abs(lastwall-ledger[-1,3]),abs(last_raw-ledger[-1,4]),abs(last_rest-ledger[-1,5]),abs(last_collision_raw-ledger[-1,6]),abs(last_collision_rest-ledger[-1,7]));assert ledgerr<=1e-11 and abs(residual)/rec['initial_mass_kg']<=1e-8
  inv={int(d):i for i,d in enumerate(idx)};offset=float(np.float32(W.sum()-1));scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];ghost_checks=[]
  for state in (f3,e3):
   ghost=state[[inv[int(n)] for n in nodes[:,0]]];adj=state[[inv[int(n)] for n in nodes[:,1]]];dg=offset+ghost.sum(axis=1);di=offset+adj.sum(axis=1);ug=(ghost@C)/(1+dg)[:,None];ui=(adj@C)/(1+di)[:,None];sample=state[select];sv=(sample@C)/(1+offset+sample.sum(axis=2))[:,:,None];desired=(sv*weight[:,:,None]).sum(axis=1) if rec['mode'] in ('both','exact') else ui;pe=float(np.max(abs(dg-(di+(target-di)/frac)))*scale);ve=float(np.max(abs(ug-desired)));assert pe<=1e-4 and ve<=1e-9;ghost_checks.append({'pressure_error_pa':pe,'velocity_error_lattice':ve})
  mark=original[idx].astype(bool);massscale=r['density_kg_m3']*r['spacing_m']**3;m0=float(np.sum(initial[mark]+W)*massscale);mf=float(np.sum(e3[mark]+W)*massscale);raw=mf-m0+float(ledger[:,:2].sum())-float(ledger[:,2].sum());wall=float(ledger[:,3].sum());mass=abs(raw)/m0;expanded=abs(raw-wall)/m0;assert abs(mass-rec['mass_residual_relative'])<=1e-12 and abs(expanded-rec['expanded_mass_residual_relative'])<=1e-12 and abs(wall-rec['wall_mass_kg'])<=1e-12 and abs(float(ledger[:,4].sum())-rec['wall_raw_mass_kg'])<=1e-12 and abs(float(ledger[:,5].sum())-rec['wall_rest_mass_kg'])<=1e-12 and np.max(abs(np.abs(ledger[:,3:6]).sum(axis=0)-rec['wall_absolute_accumulated_kg']))<=1e-12 and abs(float(ledger[:,6].sum())-rec['collision_raw_mass_kg'])<=1e-12 and abs(float(ledger[:,7].sum())-rec['collision_rest_mass_kg'])<=1e-12 and np.max(abs(np.abs(ledger[:,[2,6,7]]).sum(axis=0)-rec['collision_absolute_accumulated_kg']))<=1e-12
  archived=None
  if rec['mode']=='both':
   prior=json.loads((oldroot/key/'report.json').read_text());assert sha(oldroot/(key+'.stdout'))==oldrun['cases'][key]['stdout_sha256'] and prior==json.loads((oldroot/(key+'.stdout')).read_text());p=oldroot/key/'terminal.f64.gz';assert sha(p)==prior['outputs'][p.name];archived=float(np.max(abs(read(p,19)-end)));assert archived<=1e-12
  checks={'completed':rec['completed'],'finite_positive_terminal':bool(np.isfinite(end).all() and np.all(end+W>0)),'reported_peak_mach':bool(rec['peak_mach_including_terminal']<=.15),'mass_without_wall_correction':mass<=1e-8,'expanded_accounting':expanded<=1e-8,'local_wall_balance':bool(rec['mode'] not in ('both','exact') or (rec['max_cell_balance_population']<=1e-12 and last_cell_error<=1e-12 and first_wall_cell_error<=1e-12)),'local_collision_balance':bool(rec['mode'] not in ('both','exact') or (rec['max_collision_balance_population']<=1e-12 and last_collision_cell_error<=1e-12 and first_collision_cell_error<=1e-12)),'net_wall_source':bool(rec['mode'] not in ('both','exact') or abs(wall)/m0<=1e-8),'net_collision_source':bool(rec['mode'] not in ('both','exact') or abs(float(ledger[:,2].sum()))/m0<=1e-8),'ghost':True};computed=None
  if rec['completed']:
   rho,velocity=field(e3,r);eo,_,_,_,ss,rr=geometric_reference(r);sel=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);refv=exact(rr[idx][sel],T);norm=np.linalg.norm(refv);rp=G*(L/2-ss[idx][sel]);v=velocity[sel];ax=v[:,0]*r['cos']+v[:,1]*r['sin'];tr=-v[:,0]*r['sin']+v[:,1]*r['cos'];pressure=(rho[sel]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;den=RHO*r['timestep_s']*4*r['spacing_m'];flow=[-ledger[-1,0]/den,ledger[-1,1]/den];computed={'velocity_error':float(np.linalg.norm(ax-refv)/norm),'pressure_error':float(np.linalg.norm(pressure-rp)/np.linalg.norm(rp)),'transverse_fraction':float(np.linalg.norm(np.column_stack((tr,v[:,2])))/norm),'port_flow_error':[float(abs(x-flux(T))/flux(T)) for x in flow]};prior=rec['reference_errors'];assert all(abs(computed[k]-prior[k])<=1e-12 for k in ('velocity_error','pressure_error','transverse_fraction')) and np.max(abs(np.array(computed['port_flow_error'])-prior['port_flow_error']))<=1e-12;checks.update({'velocity':computed['velocity_error']<=.05,'pressure':computed['pressure_error']<=.1,'transverse':computed['transverse_fraction']<=.01,'port_flow':max(computed['port_flow_error'])<=.1});states[key]=(velocity,sel,norm)
  else:checks.update({'velocity':False,'pressure':False,'transverse':False,'port_flow':False})
  results[key]={'checks':checks,'passed':all(checks.values()),'completed':rec['completed'],'steps':rec['steps_completed'],'reason':rec['stopped_reason'],'metrics':computed,'first_step_error':firsterr,'terminal_step_error':lasterr,'terminal_ledger_error_kg':ledgerr,'mass_without_wall_correction':mass,'mass_without_any_source_subtraction':abs(raw+float(ledger[:,2].sum()))/m0,'expanded_mass_residual':expanded,'cumulative_wall_mass_kg':wall,'cumulative_raw_wall_mass_kg':float(ledger[:,4].sum()),'cumulative_rest_mass_kg':float(ledger[:,5].sum()),'max_reported_cell_balance_population':rec['max_cell_balance_population'],'last_independent_cell_balance_population':last_cell_error,'collision_raw_mass_kg':float(ledger[:,6].sum()),'collision_rest_mass_kg':float(ledger[:,7].sum()),'net_collision_mass_kg':float(ledger[:,2].sum()),'max_reported_collision_balance_population':rec['max_collision_balance_population'],'last_independent_collision_balance_population':last_collision_cell_error,'first_independent_collision_balance_population':first_collision_cell_error,'first_independent_wall_balance_population':first_wall_cell_error,'initial_mass_kg':m0,'ghost_checks_first_terminal':ghost_checks,'baseline_archive_error':archived,'wall_links_per_plane':len(plane),'wall_fallback_per_plane':rec['wall_fallback'],'cap_fraction_min':rec['cap_fraction_min'],'cap_fraction_max':rec['cap_fraction_max'],'cap_below_quarter':rec['cap_below_quarter']}
 sensitivity={}
 for mode in ('both','exact'):
  keys=[f'n16-{f}x-{mode}' for f in (1,2,4)]
  if not all(k in states for k in keys):sensitivity[mode]={'passed':False,'missing':True};continue
  a,b,c=[states[k] for k in keys];d12=float(np.linalg.norm((a[0]-b[0])[a[1]])/a[2]);d24=float(np.linalg.norm((b[0]-c[0])[a[1]])/a[2]);sensitivity[mode]={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
 passed=bool(sensitivity['exact']['passed'] and all(results[f'n{n}-{f}x-exact']['passed'] for n,f in ((8,1),(16,1),(16,2),(16,4))))
 audit={'schema':'pressure-oblique-exact-cap-audit-v1','status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(root/'run.json'),'audit_script_sha256':sha(Path(__file__)),'results':results,'sensitivity':sensitivity,'candidate_gates_passed':passed,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False};(root/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps({'status':audit['status'],'sensitivity':sensitivity},indent=2))
if __name__=='__main__':main()
