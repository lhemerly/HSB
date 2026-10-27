#!/usr/bin/env python3
"""Independent audit of three-domain exchange-step sensitivity."""
import hashlib,json,math,struct
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-channel-circulation-exchange-v1';PRIOR=ROOT/'pressure-channel-vessel-trace-v1';HOLD=ROOT/'pressure-reservoir-holdout-v3';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');STEPS=(492,984,1968);MAX_STEP=.12/7872
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8');D=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def sample(report,step):
 x=report['records'][step-1];p=x['pressure_pa'];return {'p':[p[0],p[1],p[0]-p[1]],'q':[-x['inlet_outward_nominal_m3_s'],x['outlet_outward_nominal_m3_s']],'v':[z['outward_flow_m3_s'] for z in x['ports']]}
def difference(a,b,ps,qs):return {k:max(abs(x[k][i]-y[k][i])/(ps if k=='p' else qs) for x,y in zip(a,b) for i in range(len(x[k]))) for k in ('p','q','v')}
def main():
 run=json.loads((RUN/'results.json').read_text());old=json.loads((PRIOR/'results.json').read_text());ref=json.loads(REF.read_text());ra=json.loads(RA.read_text());hold=json.loads((HOLD/'results.json').read_text());rows={x['name']:x for x in run['rows']};issues=[];cases={};phases={'cpu':{},'vulkan':{}};scientific=[]
 checks={'source':all(sha(RUN/'sources'/p)==h and sha(p)==h for p,h in run['source_sha256'].items()),'binary':sha(RUN/'fixture')==run['binary_sha256'],'prior':old['passed'] and sha(PRIOR/'results.json')==run['prior_campaign_sha256'] and sha(PRIOR/'fine512'/'report.json')==run['prior_control_report_sha256'],'reference':ref['passed'] and ra['passed'] and sha(REF)==run['reference_sha256']==ra['reference_sha256'] and sha(RA)==run['reference_audit_sha256'],'build':run['build']['exit_code']==0 and run['build']['resource_passed'],'earlier_failure':not json.loads((ROOT/'pressure-channel-vessel-refinement-v1/results.json').read_text())['passed'],'row_count':len(rows)==6}
 peak={'channel_ledger_kg':0.,'global_ledger_kg':0.,'network_ledger_m3':0.,'circuit_ledger_m3':0.,'pressure_pa':0.,'port_resistance_pa':0.,'field_mass_kg':0.,'vessel_volume_m3':0.,'source_relative':0.}
 for steps in STEPS:
  case='t'+str(steps);rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==steps);ps=rc['pressure_scale_pa'];qs=rc['flow_scale_m3_s'];seed=HOLD/('holdout-24-'+str(steps))/'initial.f32';sr=next(x for x in hold['rows'] if x['name']=='holdout-24-'+str(steps));reports={};fld={};cc={};results={};traces={};sources={};tracedata={}
  if sha(seed)!=sr['initial_sha256'] or run['inputs'][case]['seed_sha256']!=sr['initial_sha256']:issues.append('seed '+case)
  for backend in ('cpu','vulkan'):
   name=case+'-'+backend;row=rows.get(name);folder=RUN/name
   if row is None or row['status']!='completed' or not row['resource_passed'] or not (folder/'report.json').exists():issues.append('run '+name);continue
   if any(sha(folder/f)!=h for f,h in row['files'].items()) or sha(RUN/(name+'.stdout'))!=row['stdout_sha256'] or sha(RUN/(name+'.stderr'))!=row['stderr_sha256']:issues.append('hash '+name)
   rep=json.loads((folder/'report.json').read_text());reports[backend]=rep
   if rep!=row['report'] or sha(folder/'initial.f32')!=sr['initial_sha256'] or row['timed_out'] or row['rss_violation'] or row['headroom_violation'] or row['wall_s']>120 or row['peak_rss_kib']>2*1024**2:issues.append('resource '+name)
   if backend=='vulkan' and (row['vram_samples']<=0 or row['total_vram_bytes']-row['peak_vram_bytes']<1024**3 or rep['timing']['max_gpu_buffer_bytes']>128*1024**2 or rep['backend']['backend']!='Vulkan' or rep['backend']['device_type'] not in ('DiscreteGpu','IntegratedGpu') or rep['timing']['channel_trials']!=2*steps):issues.append('GPU '+name)
   rec=rep['records'];rho=rep['density_kg_m3'];h=rep['spacing_m'];dt=rep['timestep_s'];volumes=rep['initial_circuit_volume_m3'];vessel=rep['initial_vessel_volume_m3'];initial=rec[0]['channel_initial_mass_kg'];mass0=initial+rho*(sum(volumes)+vessel);steps_ok=len(rec)==steps
   for x in rec:
    v=x['volume_m3'];p=x['pressure_pa'];dm=x['channel_final_mass_kg']-x['channel_initial_mass_kg'];c=x['collision_mass_change_kg'];m=[x['inlet_outward_mass_kg'],x['outlet_outward_mass_kg']];newcirc=sum(v)+x['final_vessel_volume_m3'];oldcirc=sum(volumes)+vessel;source=newcirc-oldcirc-sum(m)/rho;gm=dm+rho*(newcirc-oldcirc)-c;cm=dm+sum(m)-c;net=x['final_vessel_volume_m3']-vessel-x['network_external_volume_in_m3'];circuit=sum(v)-sum(volumes)+x['network_external_volume_in_m3']-sum(m)/rho
    peak['channel_ledger_kg']=max(peak['channel_ledger_kg'],abs(cm-x['channel_mass_residual_kg']));peak['global_ledger_kg']=max(peak['global_ledger_kg'],abs(gm-x['global_mass_residual_kg']));peak['network_ledger_m3']=max(peak['network_ledger_m3'],abs(net-x['network_volume_balance_error_m3']));peak['circuit_ledger_m3']=max(peak['circuit_ledger_m3'],abs(circuit+net-source));peak['pressure_pa']=max(peak['pressure_pa'],max(abs(p[i]-(v[i]-1e-4)/[3.5e-7,7.5e-7][i]) for i in (0,1)))
    if abs(source-x['circulation_source_residual_m3'])>1e-18:issues.append('source ledger '+name)
    for i,port in enumerate(x['ports']):
     peak['port_resistance_pa']=max(peak['port_resistance_pa'],abs(port['vessel_pressure_pa']-port['compartment_pressure_pa']-1e6*port['outward_flow_m3_s']))
     if port['node']!=i or port['compartment']!=i or port['blocked'] or abs(port['compartment_pressure_pa']-p[i])>1e-12:issues.append('port '+name)
    steps_ok &= all(math.isfinite(z) and z>0 for z in v) and x['channel_maximum_mach']<=.15 and x['pressure_roundtrip_max_pa']<=1e-5 and x['probe_transfer_max_difference_kg']<=1e-13 and abs(cm)/x['channel_initial_mass_kg']<=1e-8 and abs(gm)/mass0<=1e-9
    volumes=v;vessel=x['final_vessel_volume_m3']
   absolute=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);net=math.fsum(x['collision_mass_change_kg'] for x in rec);relative=absolute/rep['collision_source_reference_mass_kg'];peak['source_relative']=max(peak['source_relative'],relative);sources[backend]={'absolute_kg':absolute,'net_kg':net,'relative':relative};cc[backend+'_steps']=steps_ok;cc[backend+'_source']=relative<=1e-8 and abs(absolute-rep['collision_source_accumulated_kg'])<=1e-23
   ds=[z for x in rec for z in (x['network_substeps_s'] or [])];tracedata[backend]={'count':len(ds),'tiny_count':sum(z<1e-12 for z in ds),'retries':sum(x['network_attempts']-x['network_steps'] for x in rec),'sum_s':math.fsum(ds),'max_non_tiny_deviation_s':max((abs(z-MAX_STEP) for z in ds if z>=1e-12),default=0.)};cc[backend+'_trace']=all(x['network_substeps_s'] is not None and len(x['network_substeps_s'])==x['network_steps'] for x in rec) and all(math.isfinite(z) and z>0 for z in ds) and abs(math.fsum(ds)-.12)<=1e-12 and tracedata[backend]['max_non_tiny_deviation_s']<=1e-12;traces[backend]=[[struct.pack('<d',z).hex() for z in (x['network_substeps_s'] or [])] for x in rec]
   for filename,index in [('initial.f32',0),('final.f32',-1)]:
    f=np.fromfile(folder/filename,dtype='<f4').astype('f8').reshape(24,24,24,19)+W;density=f.sum(-1);velocity=(f@D)/density[...,None]*(h/dt);pressure=(density-1)*rho*(h/dt)**2/3;mass=float(density[:,:,1:-1].sum()*rho*h**3);target=rec[index]['channel_initial_mass_kg' if index==0 else 'channel_final_mass_kg'];peak['field_mass_kg']=max(peak['field_mass_kg'],abs(mass-target))
    if not np.all(np.isfinite(f)) or not np.all(f>0):issues.append('field '+name)
    if index==-1:fld[backend]=(pressure[:,:,1:-1],velocity[:,:,1:-1,:])
   values=rep['final_cells'];peak['vessel_volume_m3']=max(peak['vessel_volume_m3'],abs(math.fsum(x['area_m2'] for x in values)*.01/512-rec[-1]['final_vessel_volume_m3']))
   if len(values)!=512 or any(not math.isfinite(x['area_m2']) or x['area_m2']<=0 or not math.isfinite(x['flow_m3_s']) for x in values):issues.append('cells '+name)
   pe=[];qe=[];ve=[];samples=[]
   for rp in rc['samples']:
    s=sample(rep,rp['step']);samples.append(s);pe.append(max(abs(s['p'][i]-([*rp['pressure_pa'],rp['pressure_difference_pa']][i])) for i in range(3))/ps);qe.append(max(abs(z-rp['channel_flow_m3_s']) for z in s['q'])/qs);ve.append(max(abs(s['v'][i]-rp['vessel_outward_flow_m3_s'][i]) for i in (0,1))/qs)
   results[backend]={'pressure_error':max(pe),'channel_flow_error':max(qe),'vessel_flow_error':max(ve)};cc[backend+'_reference']=max(pe+qe+ve)<=.05;phases[backend][steps]=samples
  if len(reports)!=2:continue
  cpu=reports['cpu'];gpu=reports['vulkan'];pc,uc=fld['cpu'];pg,ug=fld['vulkan'];parity=difference(phases['cpu'][steps],phases['vulkan'][steps],ps,qs);parity.update({'final_channel_pressure':float(np.max(abs(pc-pg))/ps),'final_channel_velocity_l2':float(np.linalg.norm(uc-ug)/np.linalg.norm(uc)),'final_vessel_area':max(abs(x['area_m2']-y['area_m2']) for x,y in zip(cpu['final_cells'],gpu['final_cells']))/9e-6,'final_vessel_flow':max(abs(x['flow_m3_s']-y['flow_m3_s']) for x,y in zip(cpu['final_cells'],gpu['final_cells']))/qs})
  cc.update({'parity':all(x<=.01 for x in parity.values()),'same_substeps':traces['cpu']==traces['vulkan'] and all(len(x)>0 for x in traces['cpu']),'hardware':gpu['backend']['backend']=='Vulkan' and gpu['backend']['device_type'] in ('DiscreteGpu','IntegratedGpu'),'gpu_trials':gpu['timing']['channel_trials']==2*steps,'cell_count':len(cpu['final_cells'])==len(gpu['final_cells'])==512})
  summary=run['summary'].get(case,{})
  if cc!=summary.get('checks') or any(abs(v-summary['parity'][k])>1e-12 for k,v in parity.items()) or any(abs(results[b][k]-summary['reference'][b][k])>1e-12 for b in ('cpu','vulkan') for k in results[b]) or tracedata!=summary['trace']:issues.append('metrics '+case)
  if any(abs(sources[b][k]-summary['source'][b][k])>1e-23 for b in ('cpu','vulkan') for k in ('absolute_kg','net_kg')):issues.append('source '+case)
  cases[case]={'checks':cc,'parity':parity,'reference':results,'source':sources,'trace':tracedata};scientific.append(all(cc.values()))
 gates={'complete':all(len(phases[b])==3 for b in phases)};sensitivity={};control={}
 if gates['complete']:
  for backend in ('cpu','vulkan'):
   a=difference(phases[backend][492],phases[backend][984],ps,qs);b=difference(phases[backend][984],phases[backend][1968],ps,qs);sensitivity[backend]={'492_984':a,'984_1968':b};gates[backend+'_sensitivity']=all(b[k]<=.01 and b[k]<=a[k] for k in ('p','q','v'))
  oldreport=json.loads((PRIOR/'fine512'/'report.json').read_text());rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==492);control=difference(phases['cpu'][492],[sample(oldreport,x['step']) for x in rc['samples']],ps,qs);gates['1d_control']=all(x<=.01 for x in control.values())
 scientific_pass=len(scientific)==3 and all(scientific) and all(gates.values())
 if gates!=run['gates'] or sensitivity!=run['sensitivity'] or control!=run['control'] or scientific_pass!=run['passed']:issues.append('verdict')
 checks.update({'no_issues':not issues,'ledgers':peak['channel_ledger_kg']<1e-15 and peak['global_ledger_kg']<1e-15 and peak['network_ledger_m3']<1e-18 and peak['circuit_ledger_m3']<1e-18,'pressure':peak['pressure_pa']<1e-10,'ports':peak['port_resistance_pa']<=1e-6,'fields':peak['field_mass_kg']<1e-15 and peak['vessel_volume_m3']<1e-18,'budget':peak['source_relative']<=1e-8})
 result={'schema':'pressure-channel-circulation-exchange-audit-v1','passed':all(checks.values()),'scientific_passed':scientific_pass,'checks':checks,'issues':issues,'peak':peak,'computed':cases,'gates':gates,'sensitivity':sensitivity,'control':control,'campaign_sha256':sha(RUN/'results.json'),'audit_sha256':sha(Path(__file__)),'clinical_acceptance':False};Path('docs/evidence/pressure-channel-circulation-exchange-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'scientific_passed':scientific_pass,'checks':checks,'issues':issues,'peak':peak,'gates':gates},indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
