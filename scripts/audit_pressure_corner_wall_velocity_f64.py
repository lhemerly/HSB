#!/usr/bin/env python3
"""Independent f64 wall-aware ghost replay and boundary-condition audit."""
import gzip,json,math,resource,time
from fractions import Fraction as F
import numpy as np
from audit_fractional_angle_holdout import exact,flux,H,L,RHO,G,T
from audit_pressure_cap_wall_phase import geometry
from audit_sparse_pressure_vulkan import C,W,field,multi_ledger
from run_pressure_corner_wall_velocity_f64 import ROOT,DATA,BASE,OUT as RUN,PRIOR,LINK_AUDIT,BASELINE,BASELINE_AUDIT,sha
DEST=DATA/'pressure-corner-wall-velocity-f64-audit-v1';PHASES=('x0_ym23','x17_ym23','x17_y0')
def gz(path,columns):
 with gzip.open(path,'rb') as f:data=f.read()
 return np.frombuffer(data,dtype='<f8').reshape(-1,columns)
def ratios(nodes,r,mode):
 nx,ny,_=r['dimensions'];py=F(str(r['phase_y_h']));half_height=F(8);height=F(16);n=[];ratios=[];distances=[]
 for ghost,interior,_ in nodes:
  gy=F(2*(int(ghost)//nx%ny)+1-ny,2)+py+half_height;iy=F(2*(int(interior)//nx%ny)+1-ny,2)+py+half_height
  if gy<0:dg=gy;di=iy
  elif gy>height:dg=height-gy;di=height-iy
  else:ratios.append(1.);distances.append(None);continue
  assert di>0 and dg<0;n.append(int(ghost));ratio=dg/di;ratios.append(float(ratio) if mode=='wall_velocity' else 1.);distances.append((float(dg),float(di),str(ratio)))
 assert len(n)==8
 return np.array(ratios),n,distances
def component_step(initial,sources,nodes,idx,fractions,r,applied):
 inv={int(v):k for k,v in enumerate(idx)};boundary=np.array([inv[int(v)] for v in nodes[:,0]]);adjacent=np.array([inv[int(v)] for v in nodes[:,1]]);mark=np.ones(len(idx),dtype=bool);mark[boundary]=False;inside=np.flatnonzero(mark);stream=np.empty((len(inside),19));delta=np.full(len(inside),float(np.float32(W.sum()-1)));mom=np.zeros((len(inside),3))
 for q in range(19):
  value=initial.ravel()[sources[inside,q]];stream[:,q]=value;delta+=value
  for axis in range(3):mom[:,axis]+=value*C[q,axis]
 rho=1+delta;u=mom/rho[:,None];speed=(u*u).sum(axis=1);tau=.5+3*(r['viscosity_pa_s']/r['density_kg_m3'])*r['timestep_s']/r['spacing_m']**2;omega=float(np.float32(1/tau));out=np.empty_like(initial)
 for q in range(19):
  cu=sum(u[:,j]*C[q,j] for j in range(3));eq=W[q]*(delta+rho*(3*cu+4.5*cu*cu-1.5*speed));out[inside,q]=stream[:,q]-omega*(stream[:,q]-eq)
 a=out[adjacent];d=np.full(len(nodes),float(np.float32(W.sum()-1)));mom=np.zeros((len(nodes),3))
 for q in range(19):
  d+=a[:,q]
  for axis in range(3):mom[:,axis]+=a[:,q]*C[q,axis]
 u=mom/(1+d)[:,None];ug=u*applied[:,None];speed=(u*u).sum(axis=1);speed_g=(ug*ug).sum(axis=1);scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];ghost=np.where(fractions==1,target,d+(target-d)/fractions)
 for q in range(19):
  ci=sum(u[:,j]*C[q,j] for j in range(3));cg=sum(ug[:,j]*C[q,j] for j in range(3));eg=W[q]*(ghost+(1+ghost)*(3*cg+4.5*cg*cg-1.5*speed_g));ei=W[q]*(d+(1+d)*(3*ci+4.5*ci*ci-1.5*speed));out[boundary,q]=eg+a[:,q]-ei
 return out
def check_ghost(state,nodes,idx,fractions,r,applied,distances):
 inv={int(v):i for i,v in enumerate(idx)};ghost=state[[inv[int(x)] for x in nodes[:,0]]];inner=state[[inv[int(x)] for x in nodes[:,1]]];offset=float(np.float32(W.sum()-1));dg=offset+ghost.sum(axis=1);di=offset+inner.sum(axis=1);ui=(inner@C)/(1+di)[:,None];ug=(ghost@C)/(1+dg)[:,None];scale=RHO*(r['spacing_m']/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];desired=np.where(fractions==1,target,di+(target-di)/fractions)
 density_error=float(np.max(abs(dg-desired)));velocity_error=float(np.max(abs(ug-ui*applied[:,None])));wall_error=0.
 for i,d in enumerate(distances):
  if d is not None and applied[i]!=1.:
   ghost_distance,inside_distance,_=d;t=inside_distance/(inside_distance-ghost_distance);wall_error=max(wall_error,float(np.max(abs((1-t)*ui[i]+t*ug[i]))))
 return {'density_lattice_max_error':density_error,'ghost_velocity_lattice_max_error':velocity_error,'wall_zero_velocity_lattice_max_error':wall_error,'passed':bool(density_error<=1e-10 and velocity_error<=1e-9 and wall_error<=1e-9)}
def main():
 DEST.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());assert len(run['cases'])==15
 old_run=json.loads((BASELINE/'run.json').read_text());old_audit=json.loads(BASELINE_AUDIT.read_text());sweep=json.loads(PRIOR.read_text());intersection=json.loads(LINK_AUDIT.read_text())
 assert sweep['status']=='failed' and sweep['audit_integrity']=='passed' and sweep['run_sha256']==sha(BASE/'run.json')==run['prior_run_sha256'] and sha(PRIOR)==run['prior_audit_sha256'] and intersection['integrity_passed'] and sha(LINK_AUDIT)==run['intersection_sha256'] and old_audit['status']=='passed' and old_audit['audit_integrity']=='passed' and old_audit['run_sha256']==sha(BASELINE/'run.json')==run['baseline_run_sha256'] and sha(BASELINE_AUDIT)==run['baseline_audit_sha256']
 for f,h in run['source_sha256'].items():assert sha(RUN/'sources'/f)==sha(ROOT/f)==h
 sweep_run=json.loads((BASE/'run.json').read_text());results={};states={};baseline={};failed={};cache={}
 for phase in PHASES:
  for factor in (1,2,4):
   source=BASE/f'{phase}-{factor}x-cpu'
   for f,h in sweep_run['runs'][source.name]['outputs'].items():assert sha(source/f)==h
   r=json.loads((source/'report.json').read_text());assert r['steps']==363*factor and (r['phase_x_h'],r['phase_y_h']) in ((0.,-.23),(.17,-.23),(.17,0.))
   idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8')
   if phase not in cache:cache[phase]=geometry(r)
   eo,_,_,_,x,y=cache[phase];selected=eo[idx]&(x[idx]>=.25*L)&(x[idx]<=.75*L);refv=exact(y[idx][selected],T);norm=np.linalg.norm(refv);refp=G*(L/2-x[idx][selected])
   for mode in ('unchanged','wall_velocity'):
    from_old=phase=='x0_ym23' and mode=='unchanged';key=f'{phase}-{factor}x-{mode}';name=f'{factor}x-unchanged' if from_old else key;parent=BASELINE if from_old else RUN;metadata=old_run['cases'][name] if from_old else run['cases'][name];p=parent/name
    for f,h in metadata['outputs'].items():assert sha(p/f)==h
    assert sha(parent/(name+'.stdout'))==metadata['stdout_sha256'] and sha(parent/(name+'.stderr'))==metadata['stderr_sha256']
    if metadata['exit_code']!=0 or metadata['timeout'] or metadata['rss_exceeded']:
     failed[key]={'exit_code':metadata['exit_code'],'stderr':(parent/(name+'.stderr')).read_text()[:1500]};continue
    assert metadata['peak_rss_kib']<=2*1024*1024 and metadata['wall_s']<=180
    if not from_old:assert metadata['free_before_bytes']>=24*1024**2
    rec=json.loads((p/'report.json').read_text());one=gz(p/'one.f64.gz',19);before=gz(p/'before-final.f64.gz',19);final=gz(p/'final.f64.gz',19);ledger=gz(p/'ledger.f64.gz',3);assert len(initial)==len(one)==len(before)==len(final)==len(idx) and len(ledger)==r['steps']
    applied,node_ids,distances=ratios(nodes,r,mode);expected_ratios=[d[2] for d in distances if d is not None]
    if not from_old:
     assert rec['mode']==mode and rec['steps']==r['steps'] and [x[0] for x in rec['wall_nodes']]==node_ids and np.allclose(rec['wall_velocity_ratios'],[float(F(z)) for z in expected_ratios],rtol=0,atol=1e-12)
    independent=component_step(initial,src,nodes,idx,fractions,r,applied);first=float(np.max(abs(one-independent)));assert first<=1e-12
    transfer,collision,residual=multi_ledger(before,final,src,nodes,idx,r);assert np.max(abs(transfer-ledger[-1,:2]))<=1e-11 and abs(collision-ledger[-1,2])<=1e-11 and abs(residual)/rec['initial_mass_kg']<=1e-8
    assert all(np.isfinite(z).all() and np.all(z+W>0) for z in (one,before,final)) and rec['maximum_sampled_mach']<=.15 and abs(rec['mass_balance_residual_kg'])/rec['initial_mass_kg']<=1e-8
    ghost_first=check_ghost(one,nodes,idx,fractions,r,applied,distances);ghost_final=check_ghost(final,nodes,idx,fractions,r,applied,distances);assert ghost_first['passed'] and ghost_final['passed']
    rho,velocity=field(final,r);v=velocity[selected];pressure=(rho[selected]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;den=RHO*r['timestep_s']*4*r['spacing_m'];flow=[-ledger[-1,0]/den,ledger[-1,1]/den];ve=float(np.linalg.norm(v[:,0]-refv)/norm);pe=float(np.linalg.norm(pressure-refp)/np.linalg.norm(refp));trans=float(np.linalg.norm(v[:,1:])/norm);flow_error=[float(abs(q-flux(T))/flux(T)) for q in flow];checks={'velocity':ve<=.05,'pressure':pe<=.1,'transverse':trans<=.01,'port_flow':max(flow_error)<=.1}
    results[key]={'velocity_error':ve,'pressure_error':pe,'transverse_fraction':trans,'port_flow_errors':flow_error,'port_flow_per_span_m2_s':[float(v) for v in flow],'first_step_f64_error':first,'ghost_first':ghost_first,'ghost_final':ghost_final,'wall_ratio_exact':expected_ratios,'relative_mass_residual':abs(rec['mass_balance_residual_kg'])/rec['initial_mass_kg'],'sampled_mach':rec['maximum_sampled_mach'],'checks':checks,'passed':all(checks.values())};states[key]=(velocity,rho,selected,norm,refp,r)
    if mode=='unchanged':
     saved=np.fromfile(source/'fields.f64','<f8').reshape(-1,4);uv=float(np.linalg.norm((velocity-saved[:,1:])[selected])/norm);diff=(rho[selected]-saved[selected,0])*(r['spacing_m']/r['timestep_s'])**2/3;dp=float(np.linalg.norm(diff-diff.mean())/np.linalg.norm(refp-refp.mean()));baseline[f'{phase}-{factor}']={'velocity_difference':uv,'mean_free_pressure_difference':dp,'passed':bool(uv<=.01 and dp<=.01)}
 sensitivity={};comparison={}
 for phase in PHASES:
  for mode in ('unchanged','wall_velocity'):
   keys=[f'{phase}-{f}x-{mode}' for f in (1,2,4)]
   if any(k not in states for k in keys):sensitivity[f'{phase}-{mode}']={'passed':False,'missing':True};continue
   a,b,c=[states[k] for k in keys];sel=a[2];d12=float(np.linalg.norm((a[0]-b[0])[sel])/a[3]);d24=float(np.linalg.norm((b[0]-c[0])[sel])/a[3]);sensitivity[f'{phase}-{mode}']={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
  for f in (1,2,4):
   a=results.get(f'{phase}-{f}x-unchanged');b=results.get(f'{phase}-{f}x-wall_velocity')
   if a is not None and b is not None:comparison[f'{phase}-{f}']={'velocity_error_change':b['velocity_error']-a['velocity_error'],'pressure_error_change':b['pressure_error']-a['pressure_error']}
 passed=not failed and len(results)==18 and len(baseline)==9 and all(x['passed'] for x in baseline.values()) and all(results[f'{p}-{f}x-wall_velocity']['passed'] for p in PHASES for f in (1,2,4)) and all(sensitivity[f'{p}-wall_velocity']['passed'] for p in PHASES)
 out={'status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(ROOT/'scripts/audit_pressure_corner_wall_velocity_f64.py'),'results':results,'baseline_agreement':baseline,'sensitivity':sensitivity,'comparison':comparison,'failed_runs':failed,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':out['status'],'sensitivity':sensitivity,'failed_runs':failed}))
if __name__=='__main__':main()
