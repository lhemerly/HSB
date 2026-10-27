#!/usr/bin/env python3
"""Paired old/new Vulkan retarget replay with monitored hardware resources."""
import argparse,json,math,os,shutil,signal,statistics,subprocess,time
from pathlib import Path
import benchmark_direct_flow as base
import validate_synthetic_shunt as common
from benchmark_pressure_channel_circulation_refinement import metrics
ROOT=Path('data/direct-flow-validation');OLD=ROOT/'pressure-channel-cpu-retarget-v2';SPATIAL=ROOT/'pressure-channel-circulation-spatial-v1';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';AUDIT=Path('docs/evidence/pressure-channel-cpu-retarget-audit-v2.json');BITS=Path('docs/evidence/pressure-channel-cpu-retarget-bit-audit.json');SA=Path('docs/evidence/pressure-channel-circulation-spatial-audit.json');RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');GIB=1024**3
def execute(out, exe, case, backend, seed, card, deadline, label):
    name=label; folder=out/name; stdout=out/(name+'.stdout'); stderr=out/(name+'.stderr')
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

def main(out):
 start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False);old=json.loads((OLD/'results.json').read_text());audit=json.loads(AUDIT.read_text());bits=json.loads(BITS.read_text());spatial=json.loads((SPATIAL/'results.json').read_text());sa=json.loads(SA.read_text());ref=json.loads(REF.read_text());ra=json.loads(RA.read_text());priorrows={x['name']:x for x in spatial['rows']}
 if not(old['passed'] and audit['passed'] and audit['scientific_passed'] and audit['campaign_sha256']==common.sha(OLD/'results.json') and audit['audit_sha256']==common.sha('scripts/audit_pressure_channel_cpu_retarget_v2.py') and bits['passed'] and bits['campaign_sha256']==common.sha(OLD/'results.json') and bits['audit_sha256']==common.sha('scripts/audit_pressure_channel_cpu_retarget_bits.py') and common.sha(OLD/'fixture-new')==old['new_binary_sha256'] and all(common.sha(OLD/'sources'/p)==h for p,h in old['source_sha256'].items()) and spatial['passed'] and sa['passed'] and sa['scientific_passed'] and sa['campaign_sha256']==common.sha(SPATIAL/'results.json') and ref['passed'] and ra['passed'] and common.sha(REF)==ra['reference_sha256']==spatial['reference_sha256']):raise RuntimeError('prior evidence')
 paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-vulkan-retarget-plan.md','scripts/benchmark_pressure_channel_vulkan_retarget.py','scripts/audit_pressure_channel_vulkan_retarget.py','scripts/audit_pressure_channel_vulkan_retarget_bits.py','scripts/benchmark_pressure_channel_circulation_refinement.py','scripts/audit_pressure_channel_circulation_spatial.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')]
 for n in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/n).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  q=out/'sources'/p;q.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,q)
 build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel-gpu','--example','pressure_channel_circulation_spatial','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
 if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
 oldexe=out/'fixture-old';newexe=out/'fixture-new';shutil.copy2(OLD/'fixture-new',oldexe);shutil.copy2('target/release/examples/pressure_channel_circulation_spatial',newexe);seed=SPATIAL/'coarse-cpu'/'initial.f32';card=base.card_counters();rows=[];issues=[]
 order=[('coarse','vulkan','old',1),('coarse','vulkan','new',1),('coarse','vulkan','new',2),('coarse','vulkan','old',2),('coarse','vulkan','old',3),('coarse','vulkan','new',3),('fine','vulkan','old',1),('fine','vulkan','new',1),('coarse','cpu','new',1),('fine','cpu','new',1)]
 for case,backend,variant,index in order:
  name=f'{case}-{backend}-{variant}-{index}';row=execute(out,oldexe if variant=='old' else newexe,case,backend,seed,card,deadline,name);row.update({'variant':variant,'pair':index});rows.append(row)
  if row['status']!='completed':issues.append('run '+name);row['passed']=False;continue
  saved=priorrows[case+'-'+backend];arch=SPATIAL/(case+'-'+backend);prior=json.loads((arch/'report.json').read_text());rep=row['report'];rec=rep['records'];rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==rep['steps']);m=metrics(rec,rc)
  exact=rec==prior['records'] and rep['final_cells']==prior['final_cells'] and row['files']['initial.f32']==saved['files']['initial.f32'] and row['files']['final.f32']==saved['files']['final.f32'];source=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);operation=backend!='vulkan' or (rep['timing']['channel_trials']==rep['steps']*(2 if variant=='old' else 1) and (variant=='old' or rep['timing']['boundary_retargets']==rep['steps']))
  checks={'exact':exact,'operations':operation,'source':source/rep['collision_source_reference_mass_kg']<=1e-8 and abs(source-rep['collision_source_accumulated_kg'])<=1e-23,'reference':max(m['pressure_error'],m['channel_flow_error'],m['vessel_flow_error'])<=.05}
  row.update({'checks':checks,'passed':all(checks.values()),'reference':m,'source_absolute_kg':source,'prior_files':saved['files']})
  if not row['passed']:issues.append('checks '+name)
  print(json.dumps({'name':name,'passed':row['passed'],'checks':checks}),flush=True)
 oldtimes=[r['wall_s'] for r in rows if r['case']=='coarse' and r['backend']=='vulkan' and r['variant']=='old' and r['status']=='completed'];newtimes=[r['wall_s'] for r in rows if r['case']=='coarse' and r['backend']=='vulkan' and r['variant']=='new' and r['status']=='completed'];timing={'coarse_old_median_s':statistics.median(oldtimes) if oldtimes else None,'coarse_new_median_s':statistics.median(newtimes) if newtimes else None,'fine_old_s':next((r['wall_s'] for r in rows if r['name']=='fine-vulkan-old-1' and r['status']=='completed'),None),'fine_new_s':next((r['wall_s'] for r in rows if r['name']=='fine-vulkan-new-1' and r['status']=='completed'),None)}
 checks={'complete':len(rows)==10 and all(x['passed'] for x in rows),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3,'earlier_failure':not json.loads((ROOT/'pressure-channel-vessel-refinement-v1/results.json').read_text())['passed'],'beltrami_failure':not json.loads(Path('docs/evidence/direct-flow-after-continuity-beltrami-replay.json').read_text())['before_benchmark_passed']}
 result={'schema':'pressure-channel-vulkan-retarget-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'rows':rows,'timing':timing,'source_sha256':hashes,'old_binary_sha256':common.sha(oldexe),'new_binary_sha256':common.sha(newexe),'prior_sha256':common.sha(OLD/'results.json'),'prior_audit_sha256':common.sha(AUDIT),'prior_bits_sha256':common.sha(BITS),'spatial_sha256':common.sha(SPATIAL/'results.json'),'spatial_audit_sha256':common.sha(SA),'reference_sha256':common.sha(REF),'reference_audit_sha256':common.sha(RA),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False};(out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues,'timing':timing}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
