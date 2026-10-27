#!/usr/bin/env python3
"""Independent scalar corner-formula and post-stream collision checks."""
import gzip,json,math,sys,time
from pathlib import Path
import numpy as np
from audit_sparse_pressure_replay import C,O,W
from run_pressure_oblique_blend_diagnostic import ROOT,sha

RUN=Path('/dev/shm/heart-oblique-local-extension-v1')
RUN_SHA='3106bfdae539249a6c28d36f74490cc48752ebca338cffb4eac850f4ef964ef6'
def read(path,width=19):
 with gzip.open(path,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,width)
def moment(p,offset):
 d=offset+math.fsum(float(x) for x in p);u=[math.fsum(float(p[q])*int(C[q,k]) for q in range(19))/(1+d) for k in range(3)];return d,u
def even(q,d,u):
 cu=sum(u[k]*int(C[q,k]) for k in range(3));return float(W[q])*(d+(1+d)*(4.5*cu*cu-1.5*sum(v*v for v in u)))
def collide(pre,fluid,omega,offset):
 out=np.zeros_like(pre)
 for i in np.flatnonzero(fluid):
  p=pre[i];d,u=moment(p,offset);speed=sum(v*v for v in u)
  for q in range(19):
   cu=sum(u[k]*int(C[q,k]) for k in range(3));eq=float(W[q])*(d+(1+d)*(3*cu+4.5*cu*cu-1.5*speed));out[i,q]=float(p[q])-omega*(float(p[q])-eq)
  correction=sum(float(out[i,q])-float(p[q]) for q in range(19));out[i,0]-=correction
 return out
def stats(state,fluid,offset):
 max_mach=0.;over=0;nonpositive=0
 for p in state[fluid]:
  _,u=moment(p,offset);mach=math.sqrt(3*sum(x*x for x in u));max_mach=max(max_mach,mach);over+=mach>.15
  nonpositive+=sum(float(p[q])+float(W[q])<=0 for q in range(19))
 return {'maximum':max_mach,'over_limit_cells':over*4,'nonpositive_populations':nonpositive*4}

def main():
 work=Path(sys.argv[1]);t0=time.monotonic();assert sha(RUN/'run.json')==RUN_SHA;run=json.loads((RUN/'run.json').read_text());analysis=json.loads((work/'analysis.json').read_text());assert analysis['run_sha256']==RUN_SHA and sha(ROOT/'scripts/pressure_oblique_corner_counterfactual.py')==analysis['analysis_script_sha256'];inventory=json.loads((ROOT/'docs/evidence/pressure-oblique-linkwise-feasibility-analysis.json').read_text());result={}
 for key,meta in run['cases'].items():
  source=ROOT/meta['source'];case=RUN/key;rec=json.loads((case/'report.json').read_text());assert sha(RUN/(key+'.stdout'))==meta['stdout_sha256'] and rec==json.loads((RUN/(key+'.stdout')).read_text())
  for f,h in meta['input_hashes'].items():assert sha(source/f)==h
  for f,h in rec['outputs'].items():assert sha(case/f)==h
  r=json.loads((source/'report.json').read_text());nx,ny,_=r['dimensions'];plane=nx*ny;idx=np.fromfile(source/'indices.u32','<u4');base=idx[idx<plane];n=len(base);lookup={int(x):i for i,x in enumerate(base)};fluid=np.fromfile(source/'original.u8','u1')[base].astype(bool);initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19)[:n].astype('f8');caps=inventory['cases'][f"n{r['n']}-1x-exact"]['links'];missing=[v for v in caps if v['inward_one'] is None];assert len(missing)==rec['fallback_count']
  offset=float(np.float32(W.sum()-1));tau=.5+3*(r['viscosity_pa_s']/r['density_kg_m3'])*r['timestep_s']/r['spacing_m']**2;omega=float(np.float32(1/tau));scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3;ms=r['density_kg_m3']*r['spacing_m']**3*4
  stages=[('first',initial,initial,read(case/'first.f64.gz')),('terminal',read(case/'before.f64.gz'),read(case/'before_pre.f64.gz'),read(case/'terminal.f64.gz'))];rows={}
  for label,old,pre,saved_local in stages:
   saved_half=read(work/(key+'-'+label+'-half.f64.gz'));halfpre=read(work/(key+'-'+label+'-half-pre.f64.gz'));localpre=halfpre.copy();reported=analysis['cases'][key]['stages'][label];differences={};port_delta=[0.,0.];maxcap=0.;maxidentity=0.
   for v in caps:
    i=lookup[v['cell']];q=v['direction'];j=int(O[q]);a=v['fraction'];d,u=moment(pre[i],offset);ne=(float(pre[i,q])+float(pre[i,j]))/2-even(q,d,u);target=float(np.float32(r['pressure_pa'][v['port']-1]/scale))
    if v['inward_one'] is None:
     e=even(q,target,u);half=-float(old[i,j])+(2-omega)*ne+2*e;local=.5*(float(old[i,q])-float(old[i,j]))+(1+(1-a)*omega)*ne+e;difference=(float(old[i,q])+float(old[i,j]))/2+((2-a)*omega-1)*ne-e;maxidentity=max(maxidentity,abs((local-half)-difference));localpre[i,q]=local;port_delta[v['port']-1]-=(local-half)*ms;differences[(v['cell'],q)]=difference
    else:
     ni=lookup[v['inward_one']];_,un=moment(pre[ni],offset);ub=[u[k]+a*(u[k]-un[k]) for k in range(3)];half=(.5-a)*float(old[i,j])+(a-1)*float(old[ni,j])+.5*float(old[i,q])+(1-(a-1)*omega)*ne+even(q,target,ub)
    maxcap=max(maxcap,abs(half-float(halfpre[i,q])))
   assert maxcap<=1e-12 and maxidentity<=1e-12
   halfout=collide(halfpre,fluid,omega,offset);localout=collide(localpre,fluid,omega,offset);error=max(float(np.max(abs(halfout-saved_half))),float(np.max(abs(localout-saved_local))));assert error<=1e-12
   delta=localout-halfout;changed={int(base[i]) for i in np.flatnonzero(np.max(abs(delta),axis=1)>1e-14)};allowed={v['cell'] for v in missing};assert changed.issubset(allowed) and len(changed)*4==reported['changed_cells'] and len(allowed)*4==reported['allowed_cells']
   assert abs(float(np.max(abs(delta)))-reported['maximum_state_difference'])<=1e-12 and abs(2*float(np.linalg.norm(delta))-reported['state_difference_l2'])<=1e-12
   for actual,stored in zip(port_delta,reported['port_ledger_delta_kg']):assert abs(actual-stored)<=1e-17
   for v in reported['links_per_plane']:
    expected=differences[(v['cell'],v['direction'])];assert abs(expected-v['difference_population'])<=1e-12 and abs(expected-v['formula_difference'])<=1e-12
   for label2,state in (('local',localout),('same_state_half',halfout)):
    values=stats(state,fluid,offset);target=reported[label2];assert abs(values['maximum']-target['maximum'])<=1e-12 and values['over_limit_cells']==target['over_limit_cells'] and values['nonpositive_populations']==target['nonpositive_populations']
   rows[label]={'max_cap_error':maxcap,'max_identity_error':maxidentity,'max_collision_error':error,'changed_fluid_cells_per_plane':len(changed)}
  result[key]=rows
 audit={'schema':'pressure-oblique-corner-counterfactual-audit-v1','status':'passed','run_sha256':RUN_SHA,'analysis_sha256':sha(work/'analysis.json'),'audit_sha256':sha(Path(__file__)),'cases':result,'wall_s':time.monotonic()-t0};(work/'audit.json').write_text(json.dumps(audit,indent=2)+'\n');print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
