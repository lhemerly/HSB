#!/usr/bin/env python3
"""Independent rotated-distance and f64 audit of oblique ghost experiment."""
import gzip,json,math,resource,shutil,time
from decimal import Decimal,localcontext
import numpy as np
from audit_fractional_angle_holdout import geometric_reference,exact,flux,H,L,RHO,G,T
from audit_sparse_pressure_vulkan import W,field,multi_ledger
from audit_pressure_corner_wall_velocity_f64 import component_step,check_ghost
from run_pressure_oblique_wall_velocity_f64 import ROOT,DATA,HOLD,HOLD_AUDIT,TIMED,TIMED_AUDIT,BASELINE,BASELINE_AUDIT,ALIGNED,OUT as RUN,sha
DEST=DATA/'pressure-oblique-wall-velocity-f64-audit-v2'
def ratios(nodes,r,mode):
 nx,ny,_=r['dimensions'];n=r['n'];out=[];dist=[];ids=[]
 with localcontext() as ctx:
  ctx.prec=50;sqrt13=Decimal(13).sqrt();px=Decimal('0.17');py=Decimal('-0.23');height=Decimal(n)*sqrt13
  def wall_coordinate(d):
   xx=Decimal(int(d)%nx)+Decimal('.5')-Decimal(nx)/2+px;yy=Decimal(int(d)//nx%ny)+Decimal('.5')-Decimal(ny)/2+py;return -2*xx+3*yy+height/2
  for ghost,interior,_ in nodes:
   g=wall_coordinate(ghost);i=wall_coordinate(interior)
   if g<0:dg=g;di=i
   elif g>height:dg=height-g;di=height-i
   else:out.append(1.);dist.append(None);continue
   assert di>0 and dg<0;value=dg/di;assert -2<=value<0;ids.append(int(ghost));out.append(float(value) if mode=='wall_velocity' else 1.);dist.append((float(dg),float(di),float(value)))
 return np.array(out),ids,dist
def read_array(p,columns,compressed):
 if compressed:
  with gzip.open(p,'rb') as f:data=f.read()
  return np.frombuffer(data,dtype='<f8').reshape(-1,columns)
 return np.fromfile(p,'<f8').reshape(-1,columns)
def physical_ghost_check(state,nodes,idx,fractions,r,applied,distances):
 result=check_ghost(state,nodes,idx,fractions,r,applied,distances)
 # The earlier planar-aligned audit used an absolute lattice-density bound.
 # Compare pressure in Pa using the prior cap-interpolation audit's 1e-4 Pa
 # bound; retain the lattice-density value for transparency.
 scale=RHO*(r['spacing_m']/r['timestep_s'])**2/3
 result['density_pressure_error_pa']=result['density_lattice_max_error']*scale
 result['density_pressure_tolerance_pa']=1e-4
 result['passed']=bool(result['density_pressure_error_pa']<=1e-4 and result['ghost_velocity_lattice_max_error']<=1e-9 and result['wall_zero_velocity_lattice_max_error']<=1e-9)
 return result
def main():
 DEST.mkdir();start=time.monotonic();shutil.copyfile(ROOT/'scripts/audit_pressure_oblique_wall_velocity_f64.py',DEST/'audit-script.py');run=json.loads((RUN/'run.json').read_text());assert len(run['cases'])==5
 hold=json.loads((HOLD/'run.json').read_text());ha=json.loads(HOLD_AUDIT.read_text());timed=json.loads((TIMED/'run.json').read_text());ta=json.loads(TIMED_AUDIT.read_text());oldrun=json.loads((BASELINE/'run.json').read_text());olda=json.loads(BASELINE_AUDIT.read_text());aligned=json.loads(ALIGNED.read_text())
 assert ha['status']=='failed' and ha['audit_integrity']=='passed' and ha['run_sha256']==sha(HOLD/'run.json')==run['holdout_run_sha256'] and sha(HOLD_AUDIT)==run['holdout_audit_sha256']
 assert ta['status']=='failed' and ta['audit_integrity']=='passed' and ta['run_sha256']==sha(TIMED/'run.json')==run['timestep_run_sha256'] and sha(TIMED_AUDIT)==run['timestep_audit_sha256']
 assert olda['status']=='passed' and olda['audit_integrity']=='passed' and olda['run_sha256']==sha(BASELINE/'run.json')==run['baseline_run_sha256'] and sha(BASELINE_AUDIT)==run['baseline_audit_sha256'] and aligned['status']=='passed' and aligned['audit_integrity']=='passed' and sha(ALIGNED)==run['aligned_audit_sha256']
 for f,h in run['source_sha256'].items():
  assert sha(RUN/'sources'/f)==h
  if f!='scripts/audit_pressure_oblique_wall_velocity_f64.py':assert sha(ROOT/f)==h
 results={};states={};baseline={};failed={};noop={};cache={}
 for n,factors in ((8,(1,)),(16,(1,2,4)),(32,(1,2,4))):
  for factor in factors:
   base=HOLD if factor==1 else TIMED;archive=hold if factor==1 else timed;case=f'fractional-{n}-cpu' if factor==1 else f'fractional-{n}-{factor}x-cpu';source=base/case
   for f,h in archive['runs'][case]['outputs'].items():assert sha(source/f)==h
   r=json.loads((source/'report.json').read_text());assert r['n']==n and r['steps']=={8:91,16:363,32:1450}[n]*factor and r['phase_x_h']==.17 and r['phase_y_h']==-.23 and abs(r['cos']-3/math.sqrt(13))<1e-12 and abs(r['sin']-2/math.sqrt(13))<1e-12
   idx=np.fromfile(source/'indices.u32','<u4');src=np.fromfile(source/'sources.u32','<u4').reshape(-1,19);nodes=np.fromfile(source/'nodes.u32','<u4').reshape(-1,3);fractions=np.fromfile(source/'fractions.f64','<f8').reshape(-1,2)[:,1].astype('f4').astype('f8');initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19).astype('f8')
   applied,node_ids,distances=ratios(nodes,r,'wall_velocity');expected=[d[2] for d in distances if d is not None]
   if n==32:
    assert len(node_ids)==0 and np.array_equal(applied,np.ones(len(nodes)))
    previous=(ha if factor==1 else ta)['results'][case];noop[str(factor)]={'affected_nodes':0,'candidate_not_executed':True,'saved_pressure_error':previous['pressure_error'],'saved_velocity_error':previous['velocity_error'],'pressure_within_10_percent':bool(previous['pressure_error']<=.1)};continue
   assert len(node_ids)==4 and np.all((np.array(expected)>=-2.)&(np.array(expected)<0))
   if n not in cache:cache[n]=geometric_reference(r)
   eo,_,_,_,ss,rr=cache[n];selected=eo[idx]&(ss[idx]>=.25*L)&(ss[idx]<=.75*L);refv=exact(rr[idx][selected],T);norm=np.linalg.norm(refv);refp=G*(L/2-ss[idx][selected])
   for mode in ('unchanged','wall_velocity'):
    is_old=n==16 and mode=='unchanged';name=f'{factor}x' if is_old else f'{n}-{factor}x-{mode}';parent=BASELINE if is_old else RUN;metadata=oldrun['cases'][name] if is_old else run['cases'][name];p=parent/name;key=f'{n}-{factor}x-{mode}'
    for f,h in metadata['outputs'].items():assert sha(p/f)==h
    assert sha(parent/(name+'.stdout'))==metadata['stdout_sha256'] and sha(parent/(name+'.stderr'))==metadata['stderr_sha256']
    if metadata['exit_code']!=0 or metadata['timeout'] or metadata['rss_exceeded']:
     failed[key]={'exit_code':metadata['exit_code'],'stderr':(parent/(name+'.stderr')).read_text()[:1500]};continue
    assert metadata['peak_rss_kib']<=2*1024*1024 and metadata['wall_seconds' if is_old else 'wall_s']<=180
    if not is_old:assert metadata['free_before_bytes']>=24*1024**2
    rec=json.loads((p/'report.json').read_text());one=read_array(p/('one.f64' if is_old else 'one.f64.gz'),19,not is_old);before=read_array(p/('before-final.f64' if is_old else 'before-final.f64.gz'),19,not is_old);final=read_array(p/('final.f64' if is_old else 'final.f64.gz'),19,not is_old);ledger=read_array(p/('ledger.f64' if is_old else 'ledger.f64.gz'),3,not is_old);assert len(initial)==len(one)==len(before)==len(final)==len(idx) and len(ledger)==r['steps']
    use=applied if mode=='wall_velocity' else np.ones(len(nodes))
    if not is_old:assert rec['mode']==mode and rec['steps']==r['steps'] and [x[0] for x in rec['wall_nodes']]==node_ids and np.allclose(rec['wall_velocity_ratios'],expected,rtol=0,atol=1e-10)
    independent=component_step(initial,src,nodes,idx,fractions,r,use);first=float(np.max(abs(one-independent)));assert first<=1e-12
    transfer,collision,residual=multi_ledger(before,final,src,nodes,idx,r);assert np.max(abs(transfer-ledger[-1,:2]))<=1e-11 and abs(collision-ledger[-1,2])<=1e-11 and abs(residual)/rec['initial_mass_kg']<=1e-8
    positive=all(np.isfinite(z).all() and np.all(z+W>0) for z in (one,before,final));mass=abs(rec['mass_balance_residual_kg'])/rec['initial_mass_kg'];mach=rec['maximum_sampled_mach'];ghost_first=physical_ghost_check(one,nodes,idx,fractions,r,use,distances);ghost_final=physical_ghost_check(final,nodes,idx,fractions,r,use,distances);assert ghost_first['passed'] and ghost_final['passed']
    rho,velocity=field(final,r);v=velocity[selected];axial=v[:,0]*r['cos']+v[:,1]*r['sin'];transverse=-v[:,0]*r['sin']+v[:,1]*r['cos'];pressure=(rho[selected]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3;den=RHO*r['timestep_s']*4*r['spacing_m'];flow=[-ledger[-1,0]/den,ledger[-1,1]/den];ve=float(np.linalg.norm(axial-refv)/norm);pe=float(np.linalg.norm(pressure-refp)/np.linalg.norm(refp));tr=float(np.linalg.norm(np.column_stack((transverse,v[:,2])))/norm);flow_error=[float(abs(q-flux(T))/flux(T)) for q in flow];checks={'velocity':ve<=.05,'pressure':pe<=.1,'transverse':tr<=.01,'port_flow':max(flow_error)<=.1,'positive_samples':positive,'mass':mass<=1e-8,'sampled_mach':mach<=.15}
    results[key]={'velocity_error':ve,'pressure_error':pe,'transverse_fraction':tr,'port_flow_errors':flow_error,'port_flow_per_span_m2_s':[float(v) for v in flow],'first_step_f64_error':first,'ghost_first':ghost_first,'ghost_final':ghost_final,'wall_ratios':expected,'relative_mass_residual':mass,'sampled_mach':mach,'checks':checks,'passed':all(checks.values())};states[key]=(velocity,rho,selected,norm,refp,r)
    if mode=='unchanged':
     saved=np.fromfile(source/'fields.f64','<f8').reshape(-1,4);uv=float(np.linalg.norm((velocity-saved[:,1:])[selected])/norm);diff=(rho[selected]-saved[selected,0])*(r['spacing_m']/r['timestep_s'])**2/3;dp=float(np.linalg.norm(diff-diff.mean())/np.linalg.norm(refp-refp.mean()));baseline[f'{n}-{factor}']={'velocity_difference':uv,'mean_free_pressure_difference':dp,'passed':bool(uv<=.01 and dp<=.01)}
 sensitivity={}
 for mode in ('unchanged','wall_velocity'):
  keys=[f'16-{f}x-{mode}' for f in (1,2,4)]
  if any(k not in states for k in keys):sensitivity[mode]={'passed':False,'missing':True};continue
  a,b,c=[states[k] for k in keys];sel=a[2];d12=float(np.linalg.norm((a[0]-b[0])[sel])/a[3]);d24=float(np.linalg.norm((b[0]-c[0])[sel])/a[3]);sensitivity[mode]={'velocity_1x_2x':d12,'velocity_2x_4x':d24,'passed':bool(d12<=.02 and d24<=.02 and d24<=d12)}
 local=not failed and len(results)==8 and len(baseline)==4 and all(v['passed'] for v in baseline.values()) and all(results[f'{n}-{f}x-wall_velocity']['passed'] for n,f in ((8,1),(16,1),(16,2),(16,4))) and sensitivity['wall_velocity']['passed']
 overall=local and all(v['pressure_within_10_percent'] for v in noop.values())
 out={'status':'passed' if overall else 'failed','candidate_local_status':'passed' if local else 'failed','audit_integrity':'passed','run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(DEST/'audit-script.py'),'results':results,'baseline_agreement':baseline,'sensitivity':sensitivity,'n32_noop':noop,'failed_runs':failed,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
 (DEST/'audit.json').write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':out['status'],'candidate_local_status':out['candidate_local_status'],'sensitivity':sensitivity,'n32_noop':noop,'failed_runs':failed}))
if __name__=='__main__':main()
