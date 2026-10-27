#!/usr/bin/env python3
"""Independent mL/mmHg terminal RK4 and flow/work checks for vascular action grid."""
import copy,hashlib,json,math,resource,sys,time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];RUN=Path(sys.argv[1]);OUT=Path(sys.argv[2]);MMHG=133.322387415
def sha(p):
 h=hashlib.sha256()
 with p.open('rb') as f:
  for b in iter(lambda:f.read(1048576),b''):h.update(b)
 return h.hexdigest()
def model(scenario,action):
 cs=copy.deepcopy(scenario['compartments']);links=copy.deepcopy(scenario['connections'])
 if action:
  if action['kind']=='scale_chamber_elastance':
   law=cs[action['compartment_index']]['pressure_law'];assert law['kind']=='chamber';law['minimum_elastance_pa_per_m3']*=action['minimum_multiplier'];law['maximum_elastance_pa_per_m3']*=action['maximum_multiplier']
  elif action['kind']=='scale_vascular_compliance':
   law=cs[action['compartment_index']]['pressure_law'];assert law['kind']=='vascular';law['compliance_m3_per_pa']*=action['multiplier']
  else:
   assert action['kind']=='restrict_connection' and action['restriction']['kind']=='resistance_multiplier';link=links[action['connection_index']];link['forward_resistance_pa_s_per_m3']*=action['restriction']['multiplier'];link['reverse_resistance_pa_s_per_m3']*=action['restriction']['multiplier']
 return cs,links
def pressures(t,v,cs):
 result=[]
 for c,x in zip(cs,v):
  stressed=x-c['unstressed_volume_m3']*1e6;law=c['pressure_law']
  if law['kind']=='vascular':p=law['reference_pressure_pa']/MMHG+stressed/(law['compliance_m3_per_pa']*1e6*MMHG)
  else:
   assert law['kind']=='chamber';phase=(t/law['period_s']-law['phase'])%1.;a=math.sin(math.pi*phase/law['active_fraction'])**2 if phase<law['active_fraction'] else 0.;p=(law['minimum_elastance_pa_per_m3']+(law['maximum_elastance_pa_per_m3']-law['minimum_elastance_pa_per_m3'])*a)*stressed/(1e6*MMHG)
  result.append(p)
 return result
def rhs(t,v,cs,links):
 p=pressures(t,v,cs);dv=[0.]*len(v)
 for link in links:
  a,b=link['from'],link['to'];dp=p[a]-p[b];r=link['forward_resistance_pa_s_per_m3'] if dp>=0 else link['reverse_resistance_pa_s_per_m3'];q=dp/(r/(MMHG*1e6));dv[a]-=q;dv[b]+=q
 return dv
def reference(t0,initial,cs,links,substeps):
 dt=.004/substeps;y=list(initial);out=[y[:]]
 for sample in range(400):
  for k in range(substeps):
   t=t0+(sample*substeps+k)*dt;k1=rhs(t,y,cs,links);k2=rhs(t+dt/2,[a+dt*b/2 for a,b in zip(y,k1)],cs,links);k3=rhs(t+dt/2,[a+dt*b/2 for a,b in zip(y,k2)],cs,links);k4=rhs(t+dt,[a+dt*b for a,b in zip(y,k3)],cs,links);y=[a+dt*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(y,k1,k2,k3,k4)]
  out.append(y[:])
 return np.asarray(out)
def fraction(a,b,absolute,relative):
 a=np.asarray(a);b=np.asarray(b);return float(np.max(abs(a-b)/(absolute+relative*np.maximum(abs(a),abs(b)))))
def raw(run,cs,links):
 assert run['status']=='passed_numerical_checks';d=run['data'];tr=d['trajectory'];times=np.asarray(tr['times_seconds']);v=np.asarray(tr['volumes_m3']);net=np.asarray(tr['cumulative_transfer_m3']);f=np.asarray(tr['directional']['cumulative_forward_m3']);b=np.asarray(tr['directional']['cumulative_reverse_m3']);assert times.shape==(402,) and v.shape==(402,8) and net.shape==f.shape==b.shape==(402,9);assert np.allclose(times[1:],np.linspace(398.4,400.,401),rtol=0,atol=1e-10) and all(np.isfinite(x).all() for x in (v,net,f,b))
 diff=np.diff(net,axis=0);tol=1e-13+1e-10*np.sum(abs(diff),axis=1);node=np.zeros((401,8))
 for i,link in enumerate(links):node[:,link['from']]-=diff[:,i];node[:,link['to']]+=diff[:,i]
 balance=float(np.max(abs(np.diff(v,axis=0)-node)/tol[:,None]));direction=float(max(np.max(np.maximum(-np.diff(f,axis=0),0)/tol[:,None]),np.max(np.maximum(-np.diff(b,axis=0),0)/tol[:,None])));periodic=float(np.max(abs(v[1:202]-v[201:402])/np.maximum(np.maximum(abs(v[1:202]),abs(v[201:402])),1e-6)));drift=float(np.max(abs(v.sum(axis=1)/v[0].sum()-1)));relation=float(np.max(abs(net-(f-b))));means=[(x[-1]-x[201])/(times[-1]-times[201]) for x in (net,f,b)];p=np.array([pressures(t,row*1e6,cs) for t,row in zip(times[201:],v[201:])])*MMHG;peaks=p[:,[0,4]].max(axis=0);work=[-math.fsum(.5*(p[i,j]+p[i-1,j])*(v[201+i,j]-v[200+i,j]) for i in range(1,201)) for j in (0,4,1)];summary=d['summary'];summary_fraction=max(fraction(means[0],summary['mean_connection_flow_m3_s'],1e-14,1e-9),fraction(means[1],summary['directional']['forward_m3_s'],1e-14,1e-9),fraction(means[2],summary['directional']['reverse_m3_s'],1e-14,1e-9),fraction(peaks,[summary['sampled_pressure_range_pa'][i][1] for i in (0,4)],1e-6,1e-9),fraction([p[:,1].min(),p[:,1].max()],summary['sampled_pressure_range_pa'][1],1e-6,1e-9));gates={'positive':bool(np.min(v)>0),'volume_conservation':drift<=1e-9,'cycle_convergence':periodic<=.005,'node_balance':balance<=1.,'directional_nonnegative':direction<=1.,'net_equals_directional':relation<=1e-12,'summary_reconstructed':summary_fraction<=1.};return {'times':times,'volumes':v,'means':means,'peaks':peaks,'work':work,'volume_change':(v[-1]-v[201]).tolist(),'gates':gates,'drift':drift,'periodic':periodic,'balance_fraction':balance,'direction_fraction':direction,'summary_fraction':summary_fraction}
def main():
 OUT.mkdir();start=time.monotonic();run=json.loads((RUN/'run.json').read_text());assert len(run['cases'])==6 and all(not x['exit_code'] and not x['timed_out'] and not x['rss_exceeded'] and x['wall_s']<=120 and x['peak_rss_kib']<=2*1024**2 for x in run['cases'].values());assert sha(RUN/'hemo-research')==run['binary_sha256'] and all(sha(RUN/'sources'/f)==h for f,h in run['source_sha256'].items()) and all(sha(RUN/f)==h for f,h in run['outputs'].items()) and all(sha(RUN/(k+'.json'))==v for k,v in run['inputs'].items())
 reports={k:json.loads((RUN/(k+'-bundle')/'report.json').read_text()) for k in ('standard','refined')};sensitivity={k:json.loads((RUN/(k+'-sensitivity.json')).read_text()) for k in ('standard','refined')};manifest=json.loads((RUN/'standard.json').read_text());rows=[]
 for si,scenario in enumerate(manifest['scenarios']):
  for ci,name in enumerate(('baseline','compliance50','compliance200','partial')):
   try:
    action=None if name=='baseline' else manifest['candidates'][ci-1]['action'];cs,links=model(scenario,action);record={mode:(reports[mode]['scenarios'][si]['baseline'] if name=='baseline' else reports[mode]['scenarios'][si]['candidates'][ci-1]['outcome']) for mode in reports};std=raw(record['standard'],cs,links);fine=raw(record['refined'],cs,links);initial=std['volumes'][1]*1e6;t0=float(std['times'][1]);r1=reference(t0,initial,cs,links,8);r2=reference(t0,initial,cs,links,16);v=std['volumes'][1:]*1e6;metrics={'volume_refinement_fraction':fraction(std['volumes'][201:],fine['volumes'][201:],1e-11,1e-4),'flow_refinement_fraction':max(fraction(x,y,1e-10,.002) for x,y in zip(std['means'],fine['means'])),'pressure_refinement_fraction':fraction(std['peaks'],fine['peaks'],1.,.002),'reference_refinement_fraction':fraction(r1,r2,.01,1e-4),'reference_agreement_fraction':fraction(v,r2,.01,1e-4),'work_refinement_fraction':fraction(std['work'],fine['work'],1e-4,.01)};gates={'standard_'+k:v for k,v in std['gates'].items()};gates.update({'refined_'+k:v for k,v in fine['gates'].items()});gates.update({k.removesuffix('_fraction'):v<=1. for k,v in metrics.items()});work_errors=[]
    for mode,record_raw in [('standard',std),('refined',fine)]:
     for j in (0,1,2):
      # Each sensitivity row carries its scenario's baseline and candidate values.
      cindex=0 if name=='baseline' else ci-1;pair=sensitivity[mode]['candidates'][cindex]['metrics'][j]['scenario_pairs'][si];value=pair['baseline' if name=='baseline' else 'candidate'];work_errors.append(abs(value-record_raw['work'][j]))
    gates['work_reconstruction']=max(work_errors)<=1e-10
    wrong_pressure=None
    if action and action['kind']=='scale_vascular_compliance':
     wrong_cs,_=model(scenario,None);wrong_pressure=float(max(abs((pressures(t,row*1e6,cs)[1]-pressures(t,row*1e6,wrong_cs)[1])*MMHG) for t,row in zip(std['times'][201:],std['volumes'][201:])));gates['modified_law_distinguishable']=bool(wrong_pressure>1.)
    refpath=OUT/(scenario['id']+'-'+name+'-reference.json.gz');import gzip
    with gzip.open(refpath,'wt',compresslevel=6) as f:json.dump({'times':std['times'][1:].tolist(),'rk4_0005_ml':r1.tolist(),'rk4_00025_ml':r2.tolist()},f,separators=(',',':'))
    rows.append({'scenario':scenario['id'],'candidate':name,'passed':all(gates.values()),'gates':gates,'metrics':metrics,'work_j':std['work'],'volume_change_m3':[std['volume_change'][0],std['volume_change'][4],std['volume_change'][1]],'max_work_reconstruction_error_j':max(work_errors),'max_wrong_pressure_law_discrepancy_pa':wrong_pressure,'reference_sha256':sha(refpath),'standard_checks':{k:std[k] for k in ('drift','periodic','balance_fraction','direction_fraction','summary_fraction')}})
   except (AssertionError,KeyError,ValueError,TypeError,IndexError,OverflowError) as exc:rows.append({'scenario':scenario['id'],'candidate':name,'passed':False,'error':repr(exc)})
   print(scenario['id'],name,rows[-1]['passed'],flush=True)
 audit={'schema':'circuit-vascular-action-grid-audit-v1','status':'passed' if len(rows)==8 and all(x['passed'] for x in rows) else 'failed','clinical_validation':False,'run_sha256':sha(RUN/'run.json'),'audit_script_sha256':sha(Path(__file__)),'rows':rows,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss};(OUT/'audit.json').write_text(json.dumps(audit,indent=2,allow_nan=False)+'\n');print(json.dumps({'status':audit['status'],'rows':len(rows),'failed':[{'scenario':x['scenario'],'candidate':x['candidate'],'error':x.get('error'),'gates':[k for k,v in x.get('gates',{}).items() if not v]} for x in rows if not x['passed']]}),flush=True)
if __name__=='__main__':main()
