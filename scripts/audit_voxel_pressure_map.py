#!/usr/bin/env python3
"""Independent graph and numerical checks of the exploratory mapped-port campaign."""
import json,resource,time
from pathlib import Path
import numpy as np
from audit_sparse_pressure_vulkan import C,O,field,f64_step,multi_ledger,topology
from run_voxel_pressure_map import ROOT,D,OUT as RUN,GRID,LABEL,PRIOR,AUDIT,sha
DEST=D/'voxel-pressure-map-audit-v1'
def main():
 DEST.mkdir();start=time.monotonic(); run=json.loads((RUN/'run.json').read_text()); prior=json.loads(PRIOR.read_text());pa=json.loads(AUDIT.read_text())
 assert pa['status']=='passed' and pa['resource_passed'] and pa['run_sha256']==run['prior_run_sha256']==sha(PRIOR) and run['prior_audit_sha256']==sha(AUDIT)
 for name,h in prior['runs']['trace']['output_sha256'].items():assert sha(GRID/name)==h
 for name,h in prior['inputs'].items():assert sha(ROOT/name)==h
 for name,h in run['source_sha256'].items():assert sha(RUN/'sources'/name)==sha(ROOT/name)==h
 for name,h in run['binary_sha256'].items():assert sha(RUN/name)==h
 assert len(run['runs'])==5
 for name,row in run['runs'].items():
  assert row['exit_code']==0 and not row['timeout'] and not row['rss_exceeded'] and row['peak_rss_kib']<=2*1024*1024 and row['wall_seconds']<=180
  if row['backend']=='vulkan':assert row['vram_samples']>0 and not row['vram_headroom_exceeded'] and row['minimum_headroom_bytes']>=1024**3
  for p,h in row['outputs'].items():assert sha(RUN/name/p)==h
 synthetic={}
 for mode in ('legacy','corrected'):
  pair=[]
  for backend in ('cpu','vulkan'):
   path=RUN/f'{mode}-{backend}';r=json.loads((path/'report.json').read_text());mask=np.fromfile(path/'mask.u8','u1');barriers=np.fromfile(path/'barriers.u32','<u4');idx=np.fromfile(path/'indices.u32','<u4');sources=np.fromfile(path/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(path/'nodes.u32','<u4').reshape(-1,3);initial=np.fromfile(path/'initial.f32','<f4').reshape(-1,19);one=np.fromfile(path/'one.f32','<f4').reshape(-1,19);two=np.fromfile(path/'two.f32','<f4').reshape(-1,19);full=np.fromfile(path/'full.f32','<f4').reshape(-1,19);split=np.fromfile(path/'split.f32','<f4').reshape(-1,19)
   assert r['backend']==backend and r['mode']==mode and r['ports']==[2,3] and r['split_equal'] and np.array_equal(full,split) and not barriers.any() and np.isfinite(full).all()
   expected=np.zeros(512,dtype='u1'); expected_nodes=[];at=lambda x,y,z:(z*8+y)*8+x
   for z in range(2,6):
    for y in range(2,6):
     for x in range(2,6):expected[at(x,y,z)]=1
     for x,inside,p in ((1,2,2),(6,5,3)):expected[at(x,y,z)]=1;expected_nodes.append((at(x,y,z),at(inside,y,z),p))
   assert np.array_equal(mask,expected) and sorted(map(tuple,nodes.tolist()))==sorted(expected_nodes)
   topology(mask,idx,sources,np.array([8,8,8]),barriers)
   ref=f64_step(initial,sources,nodes,idx,r['ports'],r['pressure_pa'],r);err=float(np.max(abs(one-ref)));assert err<=2e-7
   transfer,collision,residual=multi_ledger(one,two,sources,nodes,idx,r);ex=r['two']['exchanges'][0]; mass=r['two']['initial_interior_mass_kg']; assert transfer[0]<0 and transfer[1]>0
   assert [x['port_id'] for x in ex['ports']]==r['ports'] and all(abs(p['outward_mass_kg']-v)<=1e-11 for p,v in zip(ex['ports'],transfer)) and abs(collision-ex['collision_mass_change_kg'])<=1e-11 and abs(residual)/mass<=1e-8
   assert abs(r['full']['mass_balance_residual_kg'])/r['full']['initial_interior_mass_kg']<=1e-8 and r['full']['maximum_mach']<=.15
   if backend=='vulkan':assert r['identity']['backend']=='Vulkan' and r['full']['gpu']['allocated_buffer_bytes']<=128*1024**2
   fields=np.fromfile(path/'fields.f64','<f8').reshape(-1,4);rho,u=field(full,r);field_err=float(np.max(abs(fields-np.column_stack((rho,u)))));assert field_err<=1e-9
   synthetic[f'{mode}-{backend}']={'f64_first_step_max':err,'field_max_abs':field_err,'reconstructed_second_step_residual_fraction':abs(residual)/mass};pair.append((r,one,two,full))
  rc,oc,tc,fc=pair[0];rg,og,tg,fg=pair[1]; pop=max(float(np.max(abs(a.astype('f8')-b.astype('f8')))) for a,b in [(oc,og),(tc,tg),(fc,fg)]);assert pop<=2e-7
  rho1,u1=field(fc,rc);rho2,u2=field(fg,rg);vel=float(np.max(abs(u1-u2)));pressure=float(np.max(abs(rho1-rho2))*(rc['spacing_m']/rc['timestep_s'])**2/3);assert vel<=1e-4 and pressure<=.001
  maxledger=0.
  for a,b in zip(rc['full']['exchanges'],rg['full']['exchanges']):
   assert a['end_time_s']==b['end_time_s']; diffs=[abs(a['collision_mass_change_kg']-b['collision_mass_change_kg'])]+[abs(x['outward_mass_kg']-y['outward_mass_kg']) for x,y in zip(a['ports'],b['ports'])];maxledger=max(maxledger,*diffs);assert max(diffs)<=1e-11
  synthetic[f'{mode}-parity']={'population_max':pop,'velocity_max_m_s':vel,'pressure_max_pa':pressure,'maximum_ledger_difference_kg':maxledger}
 # All source candidate groups independently rebuilt from original packed links.
 n=192;mask=np.fromfile(GRID/'mask.u8','u1');actual=np.fromfile(RUN/'source/augmented-mask.u8','u1');barriers=np.fromfile(RUN/'source/barriers.u32','<u4');nodes=np.fromfile(RUN/'source/nodes.u32','<u4').reshape(-1,3);r=json.loads((RUN/'source/report.json').read_text())
 bd=np.dtype([('v','<u4'),('d','i1',(3,)),('class','u1'),('face','<u4'),('fraction','<f8')]);b=np.fromfile(GRID/'boundary.bin',bd);labels=np.fromfile(LABEL,'<u4').reshape(-1,4)[:,3];resolved=b['class']<=27;assert np.array_equal(labels[b['face'][resolved]],b['class'][resolved]); groups={}
 def target(v,d):return int(v)+int(d[0])+n*int(d[1])+n*n*int(d[2])
 for x in b:
  c=int(x['class'])
  if 2<=c<=27:groups.setdefault(target(x['v'],x['d']),{'ports':set(),'records':[]})['ports'].add(c)
 for x in b:
  t=target(x['v'],x['d'])
  if t in groups:groups[t]['records'].append((int(x['v']),tuple(map(int,x['d'])),int(x['class'])))
 expected=mask.copy();expected_nodes=[];candidates=[];portcounts={i:[0,0] for i in range(2,28)};reasons={}
 for j,g in sorted(groups.items()):
  ps=sorted(g['ports']); rec=g['records']; axes=[v for v,d,c in rec if sum(abs(k) for k in d)==1];xyz=(j%n,j//n%n,j//(n*n));outer=any(v in (0,n-1) for v in xyz)
  reason='outer_grid' if outer else 'multiple_ports' if len(ps)!=1 else 'mixed_or_unresolved' if any(c!=ps[0] for _,_,c in rec) else 'no_axis' if not axes else 'multiple_axes' if len(axes)>1 else 'admitted'; interior=axes[0] if reason=='admitted' else None
  for p in ps:portcounts[p][0]+=1
  if interior is not None:expected[j]=1;expected_nodes.append((j,interior,ps[0]));portcounts[ps[0]][1]+=1
  reasons[reason]=reasons.get(reason,0)+1;candidates.append({'dense_index':j,'port_ids':ps,'reason':reason,'interior_dense_index':interior,'incident_links':len(rec)})
 assert candidates==r['candidates'] and np.array_equal(expected,actual) and np.array_equal(np.array(expected_nodes,dtype='u4'),nodes)
 for p in r['ports']:assert [p['candidate_nodes'],p['admitted_nodes']]==portcounts[p['port_id']] and p['meets_minimum']==(p['admitted_nodes']>=4)
 assert r['pressure_domain_available']==all(v[1]>=4 for v in portcounts.values())
 fd=np.dtype([('v','<u4'),('d','i1',(3,)),('class','u1')]);f=np.fromfile(GRID/'fluid.bin',fd);blocked=np.zeros(len(mask),dtype='u4');hits=f[f['class']!=0];assert not np.any(hits['class']==4)
 for x in hits:
  v=int(x['v']);d=tuple(map(int,x['d']));j=target(v,d);q=next(q for q in range(1,19) if tuple(C[q])==d);blocked[v]|=1<<q;blocked[j]|=1<<int(O[q])
 assert np.array_equal(blocked,barriers) and r['original_blocked_pairs']==len(hits)
 elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss;size=sum(p.stat().st_size for p in RUN.rglob('*') if p.is_file());assert elapsed<=180 and rss<=2*1024*1024 and size<=1024**3 and elapsed+run['campaign_seconds']<=1800
 result={'status':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(__file__),'synthetic':synthetic,'source':{'candidate_reasons':reasons,'admitted_by_port':{str(p):v[1] for p,v in portcounts.items()},'ports_below_minimum':[p for p,v in portcounts.items() if v[1]<4],'original_blocked_pairs':len(hits),'pressure_domain_available':r['pressure_domain_available']},'wall_seconds':elapsed,'peak_rss_kib':rss,'output_bytes':size,'scope':'Exploratory sampled-geometry and synthetic software comparison; neither anatomy nor clinical physics validated.'};(DEST/'audit.json').write_text(json.dumps(result,indent=2)+'\n');print(json.dumps(result,indent=2));return True
if __name__=='__main__':raise SystemExit(0 if main() else 2)
