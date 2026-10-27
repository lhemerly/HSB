#!/usr/bin/env python3
"""Independent f64 multiport/aligned checks and full archive parity audit."""
import hashlib,json,resource,sys,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'scripts'))
from audit_sparse_pressure_replay import sample,C,O,W
D=ROOT/'data/direct-flow-validation';BASE=D/'pressure-channel-adapter-v2';CPU=D/'sparse-pressure-replay-v4';CPU_AUDIT=D/'sparse-pressure-replay-audit-v3/audit.json';RUN=D/'sparse-pressure-vulkan-v2';OUT=D/'sparse-pressure-vulkan-audit-v2'
resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def sha(p):
 h=hashlib.sha256()
 with open(p,'rb') as f:
  for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
 return h.hexdigest()
def field(values,r):
 g=values.reshape(-1,19).astype(np.float64);rho=np.zeros(len(g));mom=np.zeros((len(g),3))
 for q in range(19):
  f=g[:,q]+W[q];rho+=f
  for ax in range(3):mom[:,ax]+=f*C[q,ax]
 return rho*r['density_kg_m3'],(mom/rho[:,None])*(r['spacing_m']/r['timestep_s'])
def f64_step(initial,sources,nodes,idx,ports,pressure,r):
 # Independently re-evaluate the BGK and nonequilibrium extrapolation in f64.
 inverse={int(v):k for k,v in enumerate(idx)};node_comp=np.array([inverse[int(v)] for v in nodes[:,0]],dtype=np.int64);interior_comp=np.array([inverse[int(v)] for v in nodes[:,1]],dtype=np.int64);port_index={v:i for i,v in enumerate(ports)};port=np.array([port_index[int(v)] for v in nodes[:,2]]);boundary=np.zeros(len(idx),dtype=bool);boundary[node_comp]=True;inside=np.flatnonzero(~boundary)
 g=initial.reshape(-1)[sources].astype(np.float64);offset=float(np.float32(W.sum()-1.));delta=offset+g[inside].sum(axis=1);rho=1+delta;u=(g[inside]@C)/rho[:,None];speed=(u*u).sum(axis=1);cu=u@C.T;tau=.5+3*(r['viscosity_pa_s']/r['density_kg_m3'])*r['timestep_s']/r['spacing_m']**2;omega=float(np.float32(1/tau));eq=W[None,:]*(delta[:,None]+rho[:,None]*(3*cu+4.5*cu**2-1.5*speed[:,None]));out=initial.astype(np.float64).copy();new=g[inside]-omega*(g[inside]-eq)
 if r.get('mode','legacy')=='corrected':new[:,0]-=(new-g[inside]).sum(axis=1)
 out[inside]=new;adj=out[interior_comp];d=offset+adj.sum(axis=1);u=(adj@C)/(1+d)[:,None];cu=u@C.T;speed=(u*u).sum(axis=1);target=np.asarray(pressure,dtype=np.float64)/(r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3.);target=target.astype(np.float32).astype(np.float64)[port]
 def eq(delta):return W[None,:]*(delta[:,None]+(1+delta[:,None])*(3*cu+4.5*cu**2-1.5*speed[:,None]))
 out[node_comp]=eq(target)+adj-eq(d);return out

def topology(mask,idx,sources,dims,barriers=None):
 n=int(np.prod(dims));assert len(mask)==n and np.array_equal(idx,np.flatnonzero(mask));inverse=np.full(n,np.iinfo(np.uint32).max,dtype=np.uint32);inverse[idx]=np.arange(len(idx),dtype=np.uint32);dense=idx.astype(np.int64);xyz=np.stack((dense%dims[0],dense//dims[0]%dims[1],dense//(dims[0]*dims[1])),axis=1);rank=np.arange(len(idx),dtype=np.uint32)
 if barriers is None:barriers=np.zeros(n,dtype=np.uint32)
 for q in range(19):
  other=(xyz-C[q])%dims;j=(other[:,2]*dims[1]+other[:,1])*dims[0]+other[:,0];reflected=(mask[j]==0)|((barriers[idx]&(1<<int(O[q])))!=0);expected=np.where(reflected,rank*19+int(O[q]),inverse[j]*19+q).astype(np.uint32);assert np.array_equal(expected,sources[:,q])

def multi_ledger(initial,after,sources,nodes,idx,r):
 inv={int(v):k for k,v in enumerate(idx)};bp=np.full(len(idx),-1,dtype=np.int32);portids=r['ports'];port_index={v:i for i,v in enumerate(portids)}
 for dense,_,port in nodes:bp[inv[int(dense)]]=port_index[int(port)]
 inside=np.flatnonzero(bp<0);g=initial.reshape(-1)[sources].astype(np.float64);a=after.astype(np.float64);transfers=np.zeros(len(portids))
 for q in range(1,19):
  k=inside;pi=bp[sources[k,q]//19];take=pi>=0;np.add.at(transfers,pi[take],g[k[take],q]+W[q]-(initial[k[take],O[q]].astype(np.float64)+W[O[q]]))
 scale=r['density_kg_m3']*r['spacing_m']**3;out=-transfers*scale;collision=float(np.sum(a[inside]-g[inside]))*scale;imass=float(np.sum(initial[inside].astype(np.float64)+W))*scale;fmass=float(np.sum(a[inside]+W))*scale;return out,collision,fmass-imass+out.sum()-collision

def main():
 OUT.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());cpu_run=json.loads((CPU/'run.json').read_text());cpu_audit=json.loads(CPU_AUDIT.read_text());assert cpu_audit['status']=='passed' and cpu_audit['run_sha256']==sha(CPU/'run.json') and run['cpu_run_sha256']==sha(CPU/'run.json') and run['cpu_audit_sha256']==sha(CPU_AUDIT)
 for p,h in run['source_sha256'].items():assert sha(RUN/'sources'/p)==sha(ROOT/p)==h
 for name,h in run['binary_sha256'].items():assert sha(RUN/name)==h
 assert len(run['runs'])==8
 for name,row in run['runs'].items():
  assert row['exit_code']==0 and not row['timeout'] and not row['rss_exceeded'] and row['peak_rss_kib']<=2*1024*1024 and row['wall_seconds']<=180
  if row['backend']=='vulkan':assert row['vram_samples']>0 and not row['vram_headroom_exceeded'] and row['minimum_headroom_bytes']>=1024**3
  for p,h in row['outputs'].items():assert sha(RUN/name/p)==h
 preflight={}
 for mode in ('legacy','corrected'):
  pair=[]
  for backend in ('cpu','vulkan'):
   name=f'preflight-{mode}-{backend}';path=RUN/name;r=json.loads((path/'report.json').read_text());mask=np.fromfile(path/'mask.u8','u1');idx=np.fromfile(path/'indices.u32','<u4');sources=np.fromfile(path/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(path/'nodes.u32','<u4').reshape(-1,3);initial=np.fromfile(path/'initial.f32','<f4').reshape(-1,19);after=np.fromfile(path/'one.f32','<f4').reshape(-1,19)
   assert r['backend']==backend and r['mode']==mode and len(idx)==r['fluid_cells'] and r['ports']==[3,7,42] and np.isfinite(initial).all() and np.isfinite(after).all();topology(mask,idx,sources,np.array([6,6,5]))
   # Exact independent fixture reconstruction, including node identities and seed.
   expected=np.zeros(180,dtype=np.uint8);expected_nodes=[];at=lambda x,y,z:(z*6+y)*6+x
   for z in range(1,4):
    for y in range(1,5):
     for x in range(1,5):expected[at(x,y,z)]=1
     for x,inner,p in ((0,1,3),(5,4,7)):expected[at(x,y,z)]=1;expected_nodes.append((at(x,y,z),at(inner,y,z),p))
    for x in range(1,5):expected[at(x,0,z)]=1;expected_nodes.append((at(x,0,z),at(x,1,z),42))
   assert np.array_equal(mask,expected) and np.array_equal(nodes,np.array(expected_nodes,dtype=np.uint32))
   i=np.arange(initial.size);seed=((i*37%101).astype(np.float32)-np.float32(50))*np.float32(.000001);assert np.array_equal(initial.ravel(),seed)
   reference=f64_step(initial,sources,nodes,idx,r['ports'],r['pressure_pa'],r);err=float(np.max(abs(after-reference)));assert err<=2e-7
   transfer,collision,residual=multi_ledger(initial,after,sources,nodes,idx,r);record=r['exchange'];assert [p['port_id'] for p in record['ports']]==r['ports'];assert all(abs(p['outward_mass_kg']-v)<=1e-11 for p,v in zip(record['ports'],transfer)) and abs(collision-record['collision_mass_change_kg'])<=1e-11 and abs(residual)/r['initial_interior_mass_kg']<=1e-8 and abs(r['residual_kg'])/r['initial_interior_mass_kg']<=1e-8 and r['maximum_mach']<=.15
   if backend=='vulkan':assert r['gpu']['allocated_buffer_bytes']<=128*1024**2
   preflight[name]={'f64_population_max_error':err,'reconstructed_mass_residual_fraction':abs(residual)/r['initial_interior_mass_kg']};pair.append((after,r))
  diff=float(np.max(abs(pair[0][0]-pair[1][0])));assert diff<=2e-7
  rho_cpu,u_cpu=field(pair[0][0].ravel(),pair[0][1]);rho_gpu,u_gpu=field(pair[1][0].ravel(),pair[1][1]);velocity=float(np.max(abs(u_cpu-u_gpu)));pressure=float(np.max(abs(rho_cpu-rho_gpu))*(pair[0][1]['spacing_m']/pair[0][1]['timestep_s'])**2/3.);assert velocity<=1e-4 and pressure<=.001
  ec=pair[0][1]['exchange'];eg=pair[1][1]['exchange'];assert abs(ec['collision_mass_change_kg']-eg['collision_mass_change_kg'])<=1e-11 and all(abs(a['outward_mass_kg']-b['outward_mass_kg'])<=1e-11 for a,b in zip(ec['ports'],eg['ports']))
  preflight[f'{mode}-cpu-vulkan']={'population_max':diff,'velocity_max_m_s':velocity,'pressure_max_pa':pressure}
 results={}
 for name,row in run['runs'].items():
  if not name.startswith('case-'):continue
  key=name[5:];ref=BASE/key;previous=CPU/key;path=RUN/name
  for p,h in cpu_run['runs'][key]['inputs'].items():assert sha(ref/p)==h
  for p,h in cpu_run['runs'][key]['outputs'].items():assert sha(previous/p)==h
  r=json.loads((path/'report.json').read_text());c=json.loads((previous/'report.json').read_text());old=json.loads((ref/'report.json').read_text());n=r['n'];steps=r['steps'];mass=old['initial_interior_mass_kg'];assert r['split_equal'] and r['identity']['backend']=='Vulkan' and r['full']['maximum_mach']<=.15 and abs(r['full']['mass_balance_residual_kg'])/mass<=1e-8 and r['full']['gpu']['allocated_buffer_bytes']<=128*1024**2
  gpu=np.fromfile(path/'full.f32','<f4');split=np.fromfile(path/'split.f32','<f4');cpu=np.fromfile(previous/'final.f32','<f4');assert len(gpu)==len(cpu)==n**3*19 and np.array_equal(gpu,split) and np.isfinite(gpu).all()
  pop_error=float(np.max(abs(gpu.astype(np.float64)-cpu.astype(np.float64))));assert pop_error<=2e-7;rho1,u1=field(cpu,r);rho2,u2=field(gpu,r);vel=float(np.max(abs(u1-u2)));pressure=float(np.max(abs(rho1-rho2))*(r['spacing_m']/r['timestep_s'])**2/3.);assert vel<=1e-4 and pressure<=.001
  assert len(c['exchanges'])==len(r['full']['exchanges'])==steps;max_exchange=0.
  for x,y in zip(c['exchanges'],r['full']['exchanges']):
   assert x['end_time_s']==y['end_time_s']
   for k in ('inlet_outward_mass_kg','outlet_outward_mass_kg','collision_mass_change_kg'):max_exchange=max(max_exchange,abs(x[k]-y[k]));assert abs(x[k]-y[k])<=1e-11
  targets=np.fromfile(ref/'pressure_schedule.f32','<f4');scale=r['density_kg_m3']*(r['spacing_m']/r['timestep_s'])**2/3.;mass_scale=r['density_kg_m3']*r['spacing_m']**3;selected=[]
  for item in r['selected']:
   s=item['step'];before=np.fromfile(path/f'step-{s}-before.f32','<f4');after=np.fromfile(path/f'step-{s}-after.f32','<f4');direct=sample(before,after,n,scale,mass_scale,targets[s]);diag=item['trial'];assert abs(direct['mass_balance_residual_kg'])/mass<=1e-8 and abs(diag['mass_balance_residual_kg'])/mass<=1e-8
   for k in ('inlet_outward_mass_kg','outlet_outward_mass_kg','collision_mass_change_kg'):assert abs(direct[k]-diag['exchanges'][0][k])<=1e-11
   selected.append({'step':s,'independent_residual_fraction':abs(direct['mass_balance_residual_kg'])/mass,'max_boundary_pressure_error_pa':direct['maximum_sampled_boundary_pressure_error_pa']})
  # Reconstruct the first aligned f64 step using the saved CPU fixture topology.
  mask=np.ones(n**3,dtype=np.uint8);idx=np.arange(n**3,dtype=np.uint32);barriers=np.zeros(n**3,dtype=np.uint32);nodes=[];at=lambda x,y,z:(z*n+y)*n+x
  for z in range(n):
   for y in range(n):
    for x in range(n):
     i=at(x,y,z)
     for q in range(1,19):
      dx,dy,dz=C[q];yy=y+dy
      if yy<0 or yy>=n:
       j=at((x+dx)%n,yy%n,(z+dz)%n);barriers[i]|=np.uint32(1<<q);barriers[j]|=np.uint32(1<<int(O[q]))
    nodes.extend([(at(0,y,z),at(1,y,z),1),(at(n-1,y,z),at(n-2,y,z),2)])
  xyz=np.stack((idx%n,idx//n%n,idx//(n*n)),axis=1).astype(np.int64);sources=np.empty((len(idx),19),dtype=np.uint32)
  for q in range(19):
   source=(xyz-C[q])%n;j=(source[:,2]*n+source[:,1])*n+source[:,0];blocked=(barriers[idx]&(1<<int(O[q])))!=0;sources[:,q]=np.where(blocked,idx*19+int(O[q]),j*19+q)
  before=np.fromfile(path/'step-0-before.f32','<f4').reshape(-1,19);after=np.fromfile(path/'step-0-after.f32','<f4').reshape(-1,19);rr={'spacing_m':r['spacing_m'],'timestep_s':r['timestep_s'],'density_kg_m3':r['density_kg_m3'],'viscosity_pa_s':r['viscosity_pa_s'],'mode':'legacy'}
  expected=f64_step(before,sources,np.array(nodes,dtype=np.uint32),idx,[1,2],[float(targets[0])*scale,-float(targets[0])*scale],rr);first_error=float(np.max(abs(after-expected)));assert first_error<=2e-7
  results[key]={'population_max':pop_error,'velocity_max_m_s':vel,'pressure_max_pa':pressure,'maximum_step_exchange_difference_kg':max_exchange,'one_step_f64_error':first_error,'selected':selected,'gpu_mass_residual_fraction':abs(r['full']['mass_balance_residual_kg'])/mass};print(json.dumps({'case':key,**results[key]}),flush=True)
 elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file())+sum(p.stat().st_size for p in OUT.rglob('*') if p.is_file());passed=elapsed<=180 and rss<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800
 result={'status':'passed' if passed else 'failed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(__file__),'preflight':preflight,'cases':results,'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':size,'scope':'Observed synthetic aligned and three-port software tests only; no anatomical or clinical validation.'};(OUT/'audit.json').write_text(json.dumps(result,indent=2)+'\n');return passed
if __name__=='__main__':raise SystemExit(0 if main() else 2)
