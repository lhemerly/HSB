#!/usr/bin/env python3
"""Matched-length three-domain CPU/Vulkan spatial holdout."""
import argparse,json,math,os,shutil,signal,subprocess,time
from pathlib import Path
import numpy as np
import benchmark_direct_flow as base
import validate_synthetic_shunt as common
from benchmark_pressure_channel_circulation_refinement import metrics
ROOT=Path('data/direct-flow-validation');OLD=ROOT/'pressure-channel-circulation-exchange-v1';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';AUDIT=Path('docs/evidence/pressure-channel-circulation-exchange-audit.json');RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');GIB=1024**3
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='<f4').astype('f8');D=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
def execute(out, exe, case, backend, seed, card, deadline):
    name=case+'-'+backend; folder=out/name; stdout=out/(name+'.stdout'); stderr=out/(name+'.stderr')
    gpu=backend=='vulkan'; total=int((card/'mem_info_vram_total').read_text()) if gpu and card else None
    before=base.used_bytes(card) if gpu and card else None
    command=[str(exe),case,backend,str(seed),str(folder)]
    row={'name':name,'case':case,'backend':backend,'command':command,'status':'failed','resource_passed':False,
         'initial_vram_bytes':before,'total_vram_bytes':total,'vram_samples':0,'headroom_violation':False,
         'rss_violation':False,'timed_out':False}
    if gpu and (before is None or total is None or total-before<GIB):
        row['status']='no_gpu_headroom'; return row
    start=time.monotonic(); peak=before; peak_rss=0; code=None
    with stdout.open('x') as o, stderr.open('x') as e:
        p=subprocess.Popen(command,stdout=o,stderr=e,start_new_session=True)
        while True:
            pid,status,usage=os.wait4(p.pid,os.WNOHANG)
            if pid:
                code=os.waitstatus_to_exitcode(status); p.returncode=code; break
            if gpu:
                x=base.used_bytes(card)
                if x is None:
                    row['headroom_violation']=True
                else:
                    peak=max(peak,x);row['vram_samples']+=1
                    if total-x<GIB: row['headroom_violation']=True
            try:
                for line in Path(f'/proc/{p.pid}/status').read_text().splitlines():
                    if line.startswith('VmRSS:'):
                        peak_rss=max(peak_rss,int(line.split()[1]));break
            except (FileNotFoundError,ProcessLookupError): pass
            if peak_rss>2*1024**2: row['rss_violation']=True
            if time.monotonic()-start>360 or time.monotonic()>deadline: row['timed_out']=True
            if row['headroom_violation'] or row['rss_violation'] or row['timed_out']:
                try: os.killpg(p.pid,signal.SIGKILL)
                except ProcessLookupError: pass
            time.sleep(.01)
    wall=time.monotonic()-start
    report=json.loads((folder/'report.json').read_text()) if (folder/'report.json').exists() else None
    gpu_ok=not gpu or (report is not None and row['vram_samples']>0 and total-peak>=GIB and report['timing']['max_gpu_buffer_bytes']<=128*1024**2)
    row.update({'exit_code':code,'wall_s':wall,'peak_rss_kib':max(peak_rss,usage.ru_maxrss),'peak_vram_bytes':peak,
                'stdout_sha256':common.sha(stdout),'stderr_sha256':common.sha(stderr),
                'files':{p.name:common.sha(p) for p in folder.iterdir() if p.is_file()} if folder.exists() else {},'report':report})
    row['resource_passed']=not (row['timed_out'] or row['headroom_violation'] or row['rss_violation']) and wall<=360 and row['peak_rss_kib']<=2*1024**2 and gpu_ok
    if code==0 and report and row['resource_passed']:row['status']='completed'
    print(json.dumps({'name':name,'status':row['status'],'wall_s':wall}),flush=True)
    return row

def fields(path,dim,h,dt):
 nx,ny,nz=dim;g=np.fromfile(path,dtype='<f4').astype('f8').reshape(nz,ny,nx,19);f=g+W;rho=f.sum(-1);p=(rho-1)*1060*(h/dt)**2/3;u=(f@D)/rho[...,None]*h/dt;return p[:,:,1:-1],u[:,:,1:-1,:],bool(np.all(np.isfinite(f)) and np.all(f>0))
def sample(r,ref):
 x=r['records'][ref['step']-1];p=x['pressure_pa'];return {'p':[p[0],p[1],p[0]-p[1]],'q':[-x['inlet_outward_nominal_m3_s'],x['outlet_outward_nominal_m3_s']],'v':[z['outward_flow_m3_s'] for z in x['ports']],'reference_q':ref['channel_flow_m3_s'],'midpoint_s':ref['midpoint_s'],'time_s':ref['time_s']}
def diff(a,b,ps,qs):return {k:max(abs(x[k][i]-y[k][i])/(ps if k=='p' else qs) for x,y in zip(a,b) for i in range(len(x[k]))) for k in ('p','q','v')}
def main(out):
 start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False);old=json.loads((OLD/'results.json').read_text());audit=json.loads(AUDIT.read_text());ref=json.loads(REF.read_text());ra=json.loads(RA.read_text());oldrows={x['name']:x for x in old['rows']}
 if not (old['passed'] and audit['passed'] and audit['scientific_passed'] and audit['campaign_sha256']==common.sha(OLD/'results.json') and audit['audit_sha256']==common.sha('scripts/audit_pressure_channel_circulation_exchange.py') and ref['passed'] and ra['passed'] and common.sha(REF)==ra['reference_sha256']==old['reference_sha256']):raise RuntimeError('prior evidence')
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-circulation-spatial-holdout-plan.md','scripts/benchmark_pressure_channel_circulation_spatial.py','scripts/audit_pressure_channel_circulation_spatial.py','scripts/benchmark_pressure_channel_circulation_refinement.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py','scripts/audit_pressure_channel_circulation_exchange.py','scripts/audit_pressure_channel_circulation_wavefront.py')]
 for n in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/n).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  q=out/'sources'/p;q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,q)
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel-gpu','--example','pressure_channel_circulation_spatial','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
 exe=out/'fixture';shutil.copy2('target/release/examples/pressure_channel_circulation_spatial',exe);card=base.card_counters();seed=OLD/'t492-cpu'/'initial.f32'
 if common.sha(seed)!=oldrows['t492-cpu']['files']['initial.f32']:raise RuntimeError('coarse seed')
 rows=[];issues=[];summary={};phase_samples={'cpu':{},'vulkan':{}};traces={'cpu':{},'vulkan':{}}
 for case,steps,dim in [('coarse',492,[24,24,24]),('fine',1968,[47,48,48])]:
  rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==steps);ps=rc['pressure_scale_pa'];qs=rc['flow_scale_m3_s'];group={}
  for backend in ('cpu','vulkan'):
   row=execute(out,exe,case,backend,seed,card,deadline);rows.append(row);group[backend]=row
   if row['status']!='completed':issues.append('run '+row['name'])
  if not all(x['status']=='completed' for x in group.values()):continue
  c=group['cpu']['report'];g=group['vulkan']['report'];checks={};sources={};reference={};trace={}
  for backend,rep in [('cpu',c),('vulkan',g)]:
   rec=rep['records'];mass0=rec[0]['channel_initial_mass_kg']+1060*(sum(rep['initial_circuit_volume_m3'])+rep['initial_vessel_volume_m3']);absolute=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);net=math.fsum(x['collision_mass_change_kg'] for x in rec);sources[backend]={'absolute_kg':absolute,'net_kg':net,'relative':absolute/rep['collision_source_reference_mass_kg']};durations=[v for x in rec for v in (x['network_substeps_s'] or [])];traces[backend][case]=durations;trace[backend]={'count':len(durations),'retries':sum(x['network_attempts']-x['network_steps'] for x in rec),'sum_s':math.fsum(durations)}
   checks[backend+'_steps']=len(rec)==steps and all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) and x['channel_maximum_mach']<=.15 and x['pressure_roundtrip_max_pa']<=1e-5 and x['probe_transfer_max_difference_kg']<=1e-13 and abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 and abs(x['global_mass_residual_kg'])/mass0<=1e-9 for x in rec)
   checks[backend+'_trace']=all(x['network_substeps_s'] is not None and len(x['network_substeps_s'])==x['network_steps'] for x in rec) and len(durations)==7872 and all(math.isfinite(x) and x>0 for x in durations) and trace[backend]['retries']==0 and abs(trace[backend]['sum_s']-.12)<=1e-12
   checks[backend+'_source']=sources[backend]['relative']<=1e-8 and abs(absolute-rep['collision_source_accumulated_kg'])<=1e-23
   reference[backend]=metrics(rec,rc);checks[backend+'_reference']=max(reference[backend]['pressure_error'],reference[backend]['channel_flow_error'],reference[backend]['vessel_flow_error'])<=.05;phase_samples[backend][case]=[sample(rep,x) for x in rc['samples']]
   if case=='coarse':
    oldrow=oldrows['t492-'+backend];oldrep=json.loads((OLD/('t492-'+backend)/'report.json').read_text());checks[backend+'_prior']=rec==oldrep['records'] and group[backend]['files']['final.f32']==oldrow['files']['final.f32'] and group[backend]['files']['initial.f32']==oldrow['files']['initial.f32']
  parity=diff(phase_samples['cpu'][case],phase_samples['vulkan'][case],ps,qs);h=c['spacing_m'];dt=c['timestep_s'];p,u,ok32=fields(out/(case+'-cpu')/'final.f32',dim,h,dt);q,v,ok64=fields(out/(case+'-vulkan')/'final.f32',dim,h,dt);parity.update({'final_pressure':float(np.max(abs(p-q))/ps),'final_velocity_l2':float(np.linalg.norm(u-v)/np.linalg.norm(u)),'final_area':max(abs(x['area_m2']-y['area_m2']) for x,y in zip(c['final_cells'],g['final_cells']))/9e-6,'final_vessel_flow':max(abs(x['flow_m3_s']-y['flow_m3_s']) for x,y in zip(c['final_cells'],g['final_cells']))/qs})
  checks.update({'geometry':all(r['dimensions']==dim and abs(r['length_m']-.00345)<=1e-15 and abs(r['spacing_m']*dim[1]-.0036)<=1e-15 for r in (c,g)),'initial':all(r['initial_max_pressure_error_pa']<=1e-5 and r['initial_max_speed_m_s']<=1e-12 for r in (c,g)) and group['cpu']['files']['initial.f32']==group['vulkan']['files']['initial.f32'],'positive_final':ok32 and ok64 and all(len(r['final_cells'])==512 and all(math.isfinite(v['area_m2']) and v['area_m2']>0 and math.isfinite(v['flow_m3_s']) for v in r['final_cells']) for r in (c,g)),'same_substeps':all(x['network_substeps_s']==y['network_substeps_s'] and x['network_substeps_s'] is not None for x,y in zip(c['records'],g['records'])),'parity':all(x<=.01 for x in parity.values()),'hardware':g['backend']['backend']=='Vulkan' and g['backend']['device_type'] in ('DiscreteGpu','IntegratedGpu'),'gpu_trials':g['timing']['channel_trials']==2*steps})
  summary[case]={'checks':checks,'passed':all(checks.values()),'parity':parity,'source':sources,'reference':reference,'trace':trace}
  if not summary[case]['passed']:issues.append('checks '+case)
  print(json.dumps({'case':case,'passed':summary[case]['passed'],'reference':{b:{k:reference[b][k] for k in ('pressure_error','channel_flow_error','vessel_flow_error')} for b in ('cpu','vulkan')},'parity':parity}),flush=True)
 gates={'complete':len(summary)==2};changes={};schedule={}
 if gates['complete']:
  for backend in ('cpu','vulkan'):
   co=phase_samples[backend]['coarse'];fi=phase_samples[backend]['fine'];a=traces[backend]['coarse'];b=traces[backend]['fine'];schedule[backend]={'count_coarse':len(a),'count_fine':len(b),'max_duration_difference_s':max(abs(x-y) for x,y in zip(a,b))};gates[backend+'_schedule']=len(a)==len(b)==7872 and schedule[backend]['max_duration_difference_s']<=1e-15
   gates[backend+'_pressure_refinement']=summary['fine']['reference'][backend]['pressure_error']<summary['coarse']['reference'][backend]['pressure_error'];gates[backend+'_flow_refinement']=summary['fine']['reference'][backend]['channel_flow_error']<summary['coarse']['reference'][backend]['channel_flow_error'];raw=diff(co,fi,ps,qs);residual=max(abs((y['q'][i]-x['q'][i])-(y['reference_q']-x['reference_q']))/qs for x,y in zip(co,fi) for i in (0,1));changes[backend]={'raw':raw,'channel_reference_time_corrected':residual,'samples':[{'time_s':x['time_s'],'midpoints_s':[x['midpoint_s'],y['midpoint_s']],'raw_q_difference_m3_s':[y['q'][i]-x['q'][i] for i in (0,1)],'reference_q_difference_m3_s':y['reference_q']-x['reference_q']} for x,y in zip(co,fi)]}
 checks={'complete':len(rows)==4 and len(summary)==2 and all(x['passed'] for x in summary.values()),'gates':all(gates.values()),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3,'earlier_failure':not json.loads((ROOT/'pressure-channel-vessel-refinement-v1/results.json').read_text())['passed'],'beltrami_failure':not json.loads(Path('docs/evidence/direct-flow-after-continuity-beltrami-replay.json').read_text())['before_benchmark_passed']}
 result={'schema':'pressure-channel-circulation-spatial-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'changes':changes,'schedule':schedule,'issues':issues,'rows':rows,'summary':summary,'source_sha256':hashes,'binary_sha256':common.sha(exe),'prior_sha256':common.sha(OLD/'results.json'),'prior_audit_sha256':common.sha(AUDIT),'reference_sha256':common.sha(REF),'reference_audit_sha256':common.sha(RA),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False};(out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'schedule':schedule,'changes':changes,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
