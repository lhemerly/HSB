#!/usr/bin/env python3
"""Independent eight-link, first-step, ledger and analytic f64 replay audit."""
import gzip,json,resource,shutil,time
import numpy as np
from audit_fractional_angle_holdout import exact,flux,H,L,RHO,G,T
from audit_pressure_cap_wall_phase import geometry
from audit_sparse_pressure_vulkan import C,W,field,multi_ledger
from run_pressure_corner_link_f64 import ROOT,DATA,BASE,OUT as RUN,PRIOR,LINK_AUDIT,sha
DEST=DATA/'pressure-corner-link-f64-audit-v2'
def gz(path,columns):
 with gzip.open(path,'rb') as f:data=f.read()
 return np.frombuffer(data,dtype='<f8').reshape(-1,columns)
def component_step(initial,sources,nodes,idx,fractions,r):
 inv={int(v):k for k,v in enumerate(idx)};boundary=np.array([inv[int(v)] for v in nodes[:,0]]);adjacent=np.array([inv[int(v)] for v in nodes[:,1]]);mark=np.ones(len(idx),dtype=bool);mark[boundary]=False;inside=np.flatnonzero(mark);stream=np.empty((len(inside),19));delta=np.full(len(inside),float(np.float32(W.sum()-1)));mom=np.zeros((len(inside),3))
 for q in range(19):
  v=initial.ravel()[sources[inside,q]];stream[:,q]=v;delta+=v
  for axis in range(3):mom[:,axis]+=v*C[q,axis]
 rho=1+delta;u=mom/rho[:,None];speed=(u*u).sum(axis=1);tau=.5+3*(r['viscosity_pa_s']/r['density_kg_m3'])*r['timestep_s']/r['spacing_m']**2;omega=float(np.float32(1/tau));out=np.empty_like(initial)
 for q in range(19):
  cu=sum(u[:,j]*C[q,j] for j in range(3));eq=W[q]*(delta+rho*(3*cu+4.5*cu*cu-1.5*speed));out[inside,q]=stream[:,q]-omega*(stream[:,q]-eq)
 a=out[adjacent];d=np.full(len(nodes),float(np.float32(W.sum()-1)));mom=np.zeros((len(nodes),3))
 for q in range(19):
  d+=a[:,q]
  for axis in range(3):mom[:,axis]+=a[:,q]*C[q,axis]
 u=mom/(1+d)[:,None];speed=(u*u).sum(axis=1);scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];ghost=np.where(fractions==1,target,d+(target-d)/fractions)
 for q in range(19):
  cu=sum(u[:,j]*C[q,j] for j in range(3));poly=3*cu+4.5*cu*cu-1.5*speed;eg=W[q]*(ghost+(1+ghost)*poly);ei=W[q]*(d+(1+d)*poly);out[boundary,q]=eg+a[:,q]-ei
 return out
def main():
 DEST.mkdir();start=time.monotonic();shutil.copyfile(ROOT/'scripts/audit_pressure_corner_link_f64.py',DEST/'audit-script.py');run=json.loads((RUN/'run.json').read_text());assert len(run['cases'])==6
 prior=json.loads(PRIOR.read_text());links=json.loads(LINK_AUDIT.read_text());assert prior['status']=='failed' and prior['audit_integrity']=='passed' and prior['run_sha256']==sha(BASE/'run.json')==run['prior_run_sha256'] and sha(PRIOR)==run['prior_audit_sha256'] and links['integrity_passed'] and sha(LINK_AUDIT)==run['link_audit_sha256']
 for f,h in run['source_sha256'].items():
  assert sha(RUN/'sources'/f)==h
  if f!='scripts/audit_pressure_corner_link_f64.py':assert sha(ROOT/f)==h
 previous=json.loads((BASE/'run.json').read_text());results={};states={};baseline={}
 for name,row in run['cases'].items():
  factor=int(name[0]);mode=name.split('-')[1];assert factor in (1,2,4) and mode in ('unchanged','rerouted') and row['exit_code']==0 and not row['timeout'] and not row['rss_exceeded'] and row['peak_rss_kib']<=2*1024*1024 and row['wall_s']<=180 and row['free_before_bytes']>=24*1024**2
  p=RUN/name
  for f,h in row['outputs'].items():assert sha(p/f)==h
  assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  shifted=BASE/f'x0_ym23-{factor}x-cpu';unshifted=BASE/f'x0_y0-{factor}x-cpu'
  for path in (shifted,unshifted):
   for f,h in previous['runs'][path.name]['outputs'].items():assert sha(path/f)==h
  r=json.loads((shifted/'report.json').read_text());rec=json.loads((p/'report.json').read_text());assert r['phase_x_h']==0 and r['phase_y_h']==-.23 and rec['mode']==mode and r['steps']==rec['steps']==363*factor
  idx=np.fromfile(shifted/'indices.u32','<u4');src=np.fromfile(shifted/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(shifted/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(shifted/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');initial=np.fromfile(shifted/'initial.f32','<f4').reshape(-1,19).astype('f8');one=gz(p/'one.f64.gz',19);before=gz(p/'before-final.f64.gz',19);final=gz(p/'final.f64.gz',19);ledger=gz(p/'ledger.f64.gz',3);assert len(initial)==len(one)==len(before)==len(final)==len(idx) and len(ledger)==r['steps'] and len(fractions)==len(nodes)
  inv={int(v):i for i,v in enumerate(idx)};nx,ny,_=r['dimensions'];dense=lambda xyz:(xyz[2]*ny+xyz[1])*nx+xyz[0];changes=[]
  for v in links['checks']['x0']['changed_links']:
   cell=dense(v['cell']);q=v['incoming_direction_index'];old=v['shifted_source'];new=v['unshifted_source'];od=dense(old[:3]);nd=dense(new[:3]);assert int(idx[src[inv[cell],q]//19])==od and int(src[inv[cell],q]%19)==old[3] and nd in inv;changes.append([cell,q,od,old[3],nd,new[3]])
   if mode=='rerouted':src[inv[cell],q]=inv[nd]*19+new[3]
  assert sorted(changes)==sorted(rec['changed_links']) and len(changes)==8
  ref=component_step(initial,src,nodes,idx,fractions,r);first=float(np.max(abs(one-ref)));assert first<=1e-12
  transfer,collision,residual=multi_ledger(before,final,src,nodes,idx,r);assert np.max(abs(transfer-ledger[-1,:2]))<=1e-11 and abs(collision-ledger[-1,2])<=1e-11 and abs(residual)/rec['initial_mass_kg']<=1e-8
  assert all(np.isfinite(x).all() and np.all(x+W>0) for x in (one,before,final)) and rec['maximum_sampled_mach']<=.15 and abs(rec['mass_balance_residual_kg'])/rec['initial_mass_kg']<=1e-8
  eo,_,_,_,x,y=geometry(r);selected=eo[idx]&(x[idx]>=.25*L)&(x[idx]<=.75*L);refv=exact(y[idx][selected],T);norm=np.linalg.norm(refv);refp=G*(L/2-x[idx][selected]);rho,vel=field(final,r);v=vel[selected];pfield=(rho[selected]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;rates=[-ledger[-1,0]/(RHO*r['timestep_s']*4*r['spacing_m']),ledger[-1,1]/(RHO*r['timestep_s']*4*r['spacing_m'])]
  ve=float(np.linalg.norm(v[:,0]-refv)/norm);pe=float(np.linalg.norm(pfield-refp)/np.linalg.norm(refp));trans=float(np.linalg.norm(v[:,1:])/norm);flows=[float(abs(q-flux(T))/flux(T)) for q in rates];checks={'velocity':ve<=.05,'pressure':pe<=.1,'transverse':trans<=.01,'port_flow':max(flows)<=.1}
  results[name]={'velocity_error':ve,'pressure_error':pe,'transverse_fraction':trans,'port_flow_errors':flows,'port_flow_per_span_m2_s':[float(x) for x in rates],'first_step_f64_error':first,'relative_mass_residual':abs(rec['mass_balance_residual_kg'])/rec['initial_mass_kg'],'sampled_mach':rec['maximum_sampled_mach'],'checks':checks,'passed':all(checks.values())};states[name]=(vel,rho,selected,norm,refp,r)
  if mode=='unchanged':
   saved=np.fromfile(shifted/'fields.f64','<f8').reshape(-1,4);uv=float(np.linalg.norm((vel-saved[:,1:])[selected])/norm);delta=(rho[selected]-saved[selected,0])*(r['spacing_m']/r['timestep_s'])**2/3;meanfree=delta-delta.mean();pzero=refp-refp.mean();pv=float(np.linalg.norm(meanfree)/np.linalg.norm(pzero));baseline[str(factor)]={'velocity_difference':uv,'mean_free_pressure_difference':pv,'passed':bool(uv<=.01 and pv<=.01)}
 sensitivity={}
 for mode in ('unchanged','rerouted'):
  a,b,c=[states[f'{f}x-{mode}'] for f in (1,2,4)];sel=a[2];d12=float(np.linalg.norm((a[0]-b[0])[sel])/a[3]);d24=float(np.linalg.norm((b[0]-c[0])[sel])/a[3]);sensitivity[mode]={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
 comparison={}
 for factor in (1,2,4):
  a=results[f'{factor}x-unchanged'];b=results[f'{factor}x-rerouted'];comparison[str(factor)]={'velocity_error_change':b['velocity_error']-a['velocity_error'],'pressure_error_change':b['pressure_error']-a['pressure_error'],'port_flow_change_per_span_m2_s':[y-x for x,y in zip(a['port_flow_per_span_m2_s'],b['port_flow_per_span_m2_s'])]}
 passed=all(x['passed'] for x in baseline.values()) and all(results[f'{f}x-rerouted']['passed'] for f in (1,2,4)) and sensitivity['rerouted']['passed']
 out={'status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(DEST/'audit-script.py'),'results':results,'baseline_agreement':baseline,'sensitivity':sensitivity,'comparison':comparison,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':out['status'],'baseline':baseline,'sensitivity':sensitivity,'comparison':comparison}))
if __name__=='__main__':main()
