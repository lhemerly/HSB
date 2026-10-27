#!/usr/bin/env python3
"""Audit f64 replay, storage ledger, fields and f32/f64 differences."""
import json,resource,time
import numpy as np
from audit_fractional_angle_holdout import geometric_reference,exact,H,L,RHO,G,T
from audit_sparse_pressure_vulkan import C,O,W,field,multi_ledger,topology
from run_fractional_angle_f64_diagnostic import ROOT,OUT as RUN,HOLD,HA,TIMED,TA,sha
DEST=ROOT/'data/direct-flow-validation/fractional-angle-f64-audit-v1'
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
 u=mom/(1+d)[:,None];speed=(u*u).sum(axis=1);scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;target=(np.asarray(r['pressure_pa'])/scale).astype('f4').astype('f8')[nodes[:,2]-1];frac=fractions.astype('f4').astype('f8');ghost=np.where(frac==1,target,d+(target-d)/frac)
 for q in range(19):
  cu=sum(u[:,j]*C[q,j] for j in range(3));poly=3*cu+4.5*cu*cu-1.5*speed;eg=W[q]*(ghost+(1+ghost)*poly);ei=W[q]*(d+(1+d)*poly);out[boundary,q]=eg+a[:,q]-ei
 return out

def main():
 DEST.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());hold=json.loads((HOLD/'run.json').read_text());ha=json.loads(HA.read_text());timed=json.loads((TIMED/'run.json').read_text());ta=json.loads(TA.read_text());assert run['holdout_run_sha256']==ha['run_sha256']==sha(HOLD/'run.json') and run['holdout_audit_sha256']==sha(HA) and ha['status']=='failed' and ha['audit_integrity']=='passed';assert run['timestep_run_sha256']==ta['run_sha256']==sha(TIMED/'run.json') and run['timestep_audit_sha256']==sha(TA) and ta['status']=='failed' and ta['audit_integrity']=='passed'
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 cases=[('1x',HOLD,'fractional-16-cpu',hold),('2x',TIMED,'fractional-16-2x-cpu',timed),('4x',TIMED,'fractional-16-4x-cpu',timed)];results={};states={};failed={};geo=None
 for name,base,key,archive in cases:
  row=run['cases'][name];assert sha(RUN/(name+'.stdout'))==row['stdout_sha256'] and sha(RUN/(name+'.stderr'))==row['stderr_sha256']
  for p,h in archive['runs'][key]['outputs'].items():assert sha(base/key/p)==h
  for p,h in row['outputs'].items():assert sha(RUN/name/p)==h
  if row['exit_code']!=0 or row['timeout'] or row['rss_exceeded']:
   failed[name]={'exit_code':row['exit_code'],'stderr':(RUN/(name+'.stderr')).read_text()[:1500]};continue
  assert row['wall_seconds']<=180 and row['peak_rss_kib']<=2*1024*1024
  p=base/key;r=json.loads((p/'report.json').read_text());fr=np.fromfile(p/'fractions.f64','<f8').reshape(-1,2)[:,1];idx=np.fromfile(p/'indices.u32','<u4');src=np.fromfile(p/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(p/'nodes.u32','<u4').reshape(-1,3);initial=np.fromfile(p/'initial.f32','<f4').reshape(-1,19).astype('f8');original=np.fromfile(p/'original.u8','u1');mask=np.fromfile(p/'mask.u8','u1');first=np.fromfile(RUN/name/'one.f64','<f8').reshape(-1,19);before=np.fromfile(RUN/name/'before-final.f64','<f8').reshape(-1,19);final=np.fromfile(RUN/name/'final.f64','<f8').reshape(-1,19);ledger=np.fromfile(RUN/name/'ledger.f64','<f8').reshape(-1,3);rep=json.loads((RUN/name/'report.json').read_text());f32=np.fromfile(p/'final.f32','<f4').reshape(-1,19)
  assert r['n']==16 and r['policy']=='fractional' and r['steps']=={'1x':363,'2x':726,'4x':1452}[name] and rep['steps']==r['steps'] and len(ledger)==r['steps'] and len(idx)==len(initial)==len(final) and np.isfinite(final).all();topology(mask,idx,src,np.array(r['dimensions']))
  if geo is None:geo=geometric_reference(r)
  exorig,exmask,exnodes,_,ss,rr=geo;assert np.array_equal(original,exorig) and np.array_equal(mask,exmask) and np.array_equal(nodes,exnodes)
  f64first=component_step(initial,src,nodes,idx,fr,r);err=float(np.max(abs(first-f64first)));assert err<=2e-15
  transfer,collision,lastres=multi_ledger(before,final,src,nodes,idx,r);assert np.max(abs(transfer-ledger[-1,:2]))<=1e-18 and abs(collision-ledger[-1,2])<=1e-18 and abs(lastres)/rep['initial_mass_kg']<=1e-10
  massres=rep['mass_balance_residual_kg']/rep['initial_mass_kg'];assert abs(massres)<=1e-10 and abs(rep['final_mass_kg']-rep['initial_mass_kg']+ledger[:,:2].sum()-ledger[:,2].sum()-rep['mass_balance_residual_kg'])<=1e-18
  rho64,u64=field(final,r);rho32,u32=field(f32,r);selected=exorig[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);target=exact(rr[idx][selected],T);refp=G*(L/2-ss[idx][selected]);norm=np.linalg.norm(target);pnorm=np.linalg.norm(refp);pressure=lambda rho:(rho[selected]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3.;p64=pressure(rho64);p32=pressure(rho32);vdiff=float(np.linalg.norm((u64-u32)[selected])/norm);pdiff=float(np.linalg.norm(p64-p32)/pnorm);mpdiff=float(np.linalg.norm((p64-p32)-(p64-p32).mean())/pnorm);ax64=u64[selected,0]*r['cos']+u64[selected,1]*r['sin'];ax32=u32[selected,0]*r['cos']+u32[selected,1]*r['sin'];results[name]={'velocity_f64_vs_f32':vdiff,'pressure_f64_vs_f32':pdiff,'mean_free_pressure_f64_vs_f32':mpdiff,'f64_velocity_error':float(np.linalg.norm(ax64-target)/norm),'f32_velocity_error':float(np.linalg.norm(ax32-target)/norm),'f64_pressure_error':float(np.linalg.norm(p64-refp)/pnorm),'f32_pressure_error':float(np.linalg.norm(p32-refp)/pnorm),'first_step_max_difference':err,'ledger_residual_fraction':abs(massres),'maximum_sampled_mach':rep['maximum_sampled_mach'],'agreement_passed':bool(vdiff<=.01 and pdiff<=.01 and mpdiff<=.01)};states[name]=(u64[selected],p64,target,refp)
 comparisons={}
 for first,second in [('1x','2x'),('2x','4x')]:
  if first not in states or second not in states:comparisons[f'{first}-{second}']={'missing':True};continue
  u1,p1,target,refp=states[first];u2,p2,_,_=states[second];comparisons[f'{first}-{second}']={'f64_velocity_difference':float(np.linalg.norm(u1-u2)/np.linalg.norm(target)),'f64_pressure_difference':float(np.linalg.norm(p1-p2)/np.linalg.norm(refp)),'f64_mean_free_pressure_difference':float(np.linalg.norm((p1-p2)-(p1-p2).mean())/np.linalg.norm(refp))}
 elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file());assert elapsed<=180 and rss<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800;passed=not failed and len(results)==3 and all(r['agreement_passed'] for r in results.values());output={'status':'passed' if passed else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(__file__),'cases':results,'f64_timestep_comparisons':comparisons,'failed_runs':failed,'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':size,'scope':'N=16 f64 replay of f32 initial states and rounded parameters; not independent continuum or anatomical validation.'};(DEST/'audit.json').write_text(json.dumps(output,indent=2)+'\n');print(json.dumps(output,indent=2));return passed
if __name__=='__main__':raise SystemExit(0 if main() else 2)
