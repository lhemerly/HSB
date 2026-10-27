#!/usr/bin/env python3
"""Compare both corner rules on identical saved pre/post-collision states."""
import gzip,json,sys,time
from pathlib import Path
import numpy as np
from audit_pressure_oblique_link_closure import reconstruct as half_step
from audit_pressure_oblique_local_extension import reconstruct as local_step
from audit_sparse_pressure_replay import C,O,W
from run_pressure_oblique_blend_diagnostic import ROOT,sha

RUN=Path('/dev/shm/heart-oblique-local-extension-v1')
RUN_SHA='3106bfdae539249a6c28d36f74490cc48752ebca338cffb4eac850f4ef964ef6'

def read(path,width=19):
 with gzip.open(path,'rb') as f:return np.frombuffer(f.read(),'<f8').reshape(-1,width)
def save(path,array):
 with gzip.open(path,'xb',compresslevel=6) as f:f.write(np.asarray(array,dtype='<f8').tobytes())
def mach(state,mask):
 p=state[mask];offset=float(np.float32(W.sum()-1));rho=1+offset+p.sum(axis=1);v=(p@C)/rho[:,None];m=np.sqrt(3)*np.linalg.norm(v,axis=1);return {'maximum':float(np.max(m)),'over_limit_cells':int(np.count_nonzero(m>.15)),'nonpositive_populations':int(np.count_nonzero(p+W<=0))}

def main():
 out=Path(sys.argv[1]);out.mkdir();start=time.monotonic();assert sha(RUN/'run.json')==RUN_SHA;run=json.loads((RUN/'run.json').read_text());inventory=json.loads((ROOT/'docs/evidence/pressure-oblique-linkwise-feasibility-analysis.json').read_text());results={}
 for key,meta in run['cases'].items():
  source=ROOT/meta['source'];case=RUN/key;rec=json.loads((case/'report.json').read_text());assert sha(RUN/(key+'.stdout'))==meta['stdout_sha256'] and rec==json.loads((RUN/(key+'.stdout')).read_text())
  for f,h in meta['input_hashes'].items():assert sha(source/f)==h
  for f,h in rec['outputs'].items():assert sha(case/f)==h
  r=json.loads((source/'report.json').read_text());idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);original=np.fromfile(source/'original.u8','u1');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8');mask=original[idx].astype(bool);n=len(idx)//4;nx,ny,nz=r['dimensions'];plane=nx*ny
  caps=inventory['cases'][f"n{r['n']}-1x-exact"]['links'];missing=[x for x in caps if x['inward_one'] is None];assert len(missing)==rec['fallback_count'];inv={int(x):i for i,x in enumerate(idx)}
  selected={inv[v['cell']+z*plane] for v in missing for z in range(4)};rows={};offset=float(np.float32(W.sum()-1));tau=.5+3*(r['viscosity_pa_s']/r['density_kg_m3'])*r['timestep_s']/r['spacing_m']**2;omega=float(np.float32(1/tau));scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3
  snapshots=[('first',initial,initial,np.tile(read(case/'first.f64.gz'),(4,1)),read(case/'ledger.f64.gz',8)[0]),('terminal',np.tile(read(case/'before.f64.gz'),(4,1)),np.tile(read(case/'before_pre.f64.gz'),(4,1)),np.tile(read(case/'terminal.f64.gz'),(4,1)),read(case/'ledger.f64.gz',8)[-1])]
  for stage,old,pre,saved,ledger in snapshots:
   local,local_pre,local_ledger,_,_=local_step(old,pre,idx,src,nodes,original,r,caps);half,half_pre,half_ledger,_,_=half_step(old,pre,idx,src,nodes,original,r,caps)
   error=float(np.max(abs(local-saved)));ledger_error=float(np.max(abs(local_ledger-ledger)));assert error<=1e-12 and ledger_error<=1e-17
   allowed=np.zeros_like(local_pre,dtype=bool);details=[]
   for z in range(4):
    for v in missing:
     i=inv[v['cell']+z*plane];q=v['direction'];j=int(O[q]);a=v['fraction'];p=pre[i];d=offset+float(np.sum(p));u=(p@C)/(1+d);cu=float(u@C[q]);speed=float(u@u);ee=float(W[q])*(d+(1+d)*(4.5*cu*cu-1.5*speed));noneq=(float(p[q])+float(p[j]))/2-ee;target=float(np.float32(r['pressure_pa'][v['port']-1]/scale));eb=float(W[q])*(target+(1+target)*(4.5*cu*cu-1.5*speed));rhs=(float(old[i,q])+float(old[i,j]))/2+((2-a)*omega-1)*noneq-eb;actual=float(local_pre[i,q]-half_pre[i,q]);assert abs(actual-rhs)<=1e-12;allowed[i,q]=True
     if z==0:details.append({'cell':v['cell'],'direction':q,'port':v['port'],'fraction':a,'difference_population':actual,'formula_difference':rhs,'even_nonequilibrium':noneq})
   diff=local_pre-half_pre;assert np.max(abs(diff[~allowed]))<=1e-12
   delta=local-half;changed=set(np.flatnonzero(np.max(abs(delta),axis=1)>1e-14).tolist());assert changed.issubset(selected)
   save(out/(key+'-'+stage+'-half.f64.gz'),half[:n]);save(out/(key+'-'+stage+'-half-pre.f64.gz'),half_pre[:n])
   rows[stage]={'local_reconstruction_max':error,'local_ledger_error_kg':ledger_error,'maximum_state_difference':float(np.max(abs(delta))),'state_difference_l2':float(np.linalg.norm(delta)),'changed_cells':len(changed),'allowed_cells':len(selected),'local':mach(local,mask),'same_state_half':mach(half,mask),'port_ledger_delta_kg':(local_ledger[:2]-half_ledger[:2]).tolist(),'links_per_plane':details}
  results[key]={'steps':rec['steps_completed'],'reason':rec['stopped_reason'],'stages':rows}
 result={'schema':'pressure-oblique-corner-counterfactual-v1','run_sha256':RUN_SHA,'analysis_script_sha256':sha(Path(__file__)),'plan_sha256':sha(ROOT/'docs/pressure-oblique-corner-counterfactual-plan.md'),'cases':results,'wall_s':time.monotonic()-start};(out/'analysis.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps(results,indent=2))
if __name__=='__main__':main()
