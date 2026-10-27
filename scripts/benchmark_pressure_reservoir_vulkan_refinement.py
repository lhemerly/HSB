#!/usr/bin/env python3
"""Frozen reversed-flow CPU/Vulkan refinement and resource campaign."""
import argparse, json, math, os, shutil, signal, subprocess, time
from pathlib import Path
import numpy as np
import benchmark_direct_flow as base
import validate_synthetic_shunt as common
from benchmark_pressure_reservoir_gpu import fields

ROOT = Path('data/direct-flow-validation')
OLD = ROOT/'pressure-reservoir-holdout-v3'
REFERENCE = ROOT/'pressure-reservoir-holdout-reference-v1/results.json'
CASES = (('reversed',12,123),('reversed-492',24,492),('reversed-984',24,984),('reversed-1968',24,1968))
GIB = 1024**3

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
            if time.monotonic()-start>120 or time.monotonic()>deadline: row['timed_out']=True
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
    row['resource_passed']=not (row['timed_out'] or row['headroom_violation'] or row['rss_violation']) and wall<=120 and row['peak_rss_kib']<=2*1024**2 and gpu_ok
    if code==0 and report and row['resource_passed']:row['status']='completed'
    print(json.dumps({'name':name,'status':row['status'],'wall_s':wall}),flush=True)
    return row

def evaluate(report, ref):
    rec=report['records']; ps=ref['pressure_scale_pa']; qs=ref['flow_scale_m3_s']; samples=[]
    for p in ref['modes_64_steps_32000']:
        x=rec[p['step']-1]; a,b=x['pressure_pa']; samples.append({'step':p['step'],'pressure_pa':[a,b],
          'pressure_difference_pa':a-b,'inlet_flow_m3_s':-x['inlet_outward_nominal_m3_s'],
          'outlet_flow_m3_s':x['outlet_outward_nominal_m3_s'],'reference_pressure_pa':[p['left_pressure_pa'],p['right_pressure_pa']],
          'reference_pressure_difference_pa':p['pressure_difference_pa'],'reference_flow_m3_s':p['midpoint_flow_m3_s']})
    pe=max(max(max(abs(x['pressure_pa'][i]-x['reference_pressure_pa'][i]) for i in (0,1)),abs(x['pressure_difference_pa']-x['reference_pressure_difference_pa']))/ps for x in samples)
    qe=max(max(abs(x['inlet_flow_m3_s']-x['reference_flow_m3_s']),abs(x['outlet_flow_m3_s']-x['reference_flow_m3_s']))/qs for x in samples)
    initial_mass=rec[0]['channel_initial_mass_kg']; total0=initial_mass+1060*sum(report['initial_volume_m3'])
    absolute=math.fsum(abs(x['collision_mass_change_kg']) for x in rec); net=math.fsum(x['collision_mass_change_kg'] for x in rec)
    checks={'steps':len(rec)==ref['steps'] and all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) and x['channel_maximum_mach']<=.15 and x['pressure_roundtrip_max_pa']<=1e-5 and x['probe_transfer_max_difference_kg']<=1e-13 and abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 and abs(x['global_mass_residual_kg'])/total0<=1e-9 for x in rec),
      'source_budget':report['collision_source_reference_mass_kg']==initial_mass and absolute/initial_mass<=1e-8 and abs(absolute-report['collision_source_accumulated_kg'])<=1e-23,
      'net_collision':abs(net)/initial_mass<=1e-8,'reverse_flow':samples[-1]['inlet_flow_m3_s']<0 and samples[-1]['outlet_flow_m3_s']<0 and samples[-1]['reference_flow_m3_s']<0,
      'reference':pe<=.1 and qe<=.1}
    return {'checks':checks,'pressure_error':pe,'flow_error':qe,'samples':samples,'source':{'absolute_kg':absolute,'net_kg':net,'relative':absolute/initial_mass}}

def main(out):
    start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False)
    paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-reservoir-vulkan-refinement-plan.md','scripts/benchmark_pressure_reservoir_vulkan_refinement.py','scripts/audit_pressure_reservoir_vulkan_refinement.py','scripts/benchmark_pressure_reservoir_gpu.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel-gpu','--example','pressure_reservoir_gpu_fixture','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
    if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build failed')
    exe=out/'fixture';shutil.copy2('target/release/examples/pressure_reservoir_gpu_fixture',exe);card=base.card_counters()
    old=json.loads((OLD/'results.json').read_text()); reference=json.loads(REFERENCE.read_text())
    if not old['passed'] or not reference['passed'] or common.sha(REFERENCE)!=old['reference_sha256']:raise RuntimeError('invalid baseline or reference')
    rows=[]; summaries={};inputs={};issues=[]
    for case,n,steps in CASES:
        key=f'holdout-{n}-{steps}'; oldrow=next(x for x in old['rows'] if x['name']==key); prev=OLD/key; ref=next(x for x in reference['cases'] if x['n']==n and x['steps']==steps);seed=prev/'initial.f32'
        if not oldrow['passed'] or common.sha(seed)!=oldrow['initial_sha256'] or common.sha(prev/'final.f32')!=oldrow['final_sha256'] or common.sha(prev/'report.json')!=oldrow['report_sha256']:raise RuntimeError('baseline hash '+case)
        inputs[case]={'seed_sha256':common.sha(seed),'prior_final_sha256':oldrow['final_sha256'],'prior_report_sha256':oldrow['report_sha256'],'prior_campaign_sha256':common.sha(OLD/'results.json'),'reference_sha256':common.sha(REFERENCE)}
        group={}
        for backend in ('cpu','vulkan'):
            row=execute(out,exe,case,backend,seed,card,deadline);rows.append(row);group[backend]=row
            if row['status']!='completed':issues.append('run '+row['name'])
        if not all(r['status']=='completed' for r in group.values()):continue
        cpu=group['cpu']['report']; gpu=group['vulkan']['report']; crecs=cpu['records']; grecs=gpu['records']; prior=json.loads((prev/'report.json').read_text())
        em={b:evaluate(group[b]['report'],ref) for b in ('cpu','vulkan')};ps=ref['pressure_scale_pa'];qs=ref['flow_scale_m3_s']
        h=cpu['spacing_m'];dt=cpu['timestep_s'];scale=1060*(h/dt)**2/3
        p,u=fields(out/(case+'-cpu')/'final.f32',n,scale,h/dt);q,v=fields(out/(case+'-vulkan')/'final.f32',n,scale,h/dt)
        phasep=[];phaseq=[]
        for x in ref['modes_64_steps_32000']:
            a=crecs[x['step']-1];b=grecs[x['step']-1];phasep.append(max(abs(a['pressure_pa'][0]-b['pressure_pa'][0]),abs(a['pressure_pa'][1]-b['pressure_pa'][1]),abs((a['pressure_pa'][0]-a['pressure_pa'][1])-(b['pressure_pa'][0]-b['pressure_pa'][1])))/ps)
            phaseq.append(max(abs(a[k]-b[k]) for k in ('inlet_outward_nominal_m3_s','outlet_outward_nominal_m3_s'))/qs)
        parity={'phase_pressure':max(phasep),'phase_flow':max(phaseq),'final_pressure':float(np.max(abs(p-q))/ps),'final_velocity_l2':float(np.linalg.norm(u-v)/np.linalg.norm(u))}
        checks={'cpu_frozen_replay':crecs==prior['records'] and group['cpu']['files']['initial.f32']==oldrow['initial_sha256'] and group['cpu']['files']['final.f32']==oldrow['final_sha256'],
                'initial_contract':prior['initial_max_pressure_error_pa']<=1e-5 and prior['initial_max_velocity_m_s']<=1e-12 and prior['collision_mode']=='RestMassCorrection',
                'gpu_hardware':gpu['backend']['backend']=='Vulkan' and gpu['backend']['device_type'] in ('DiscreteGpu','IntegratedGpu'),
                'gpu_two_trials_per_step':gpu['timing']['channel_trials']==2*steps,'parity':all(x<=.01 for x in parity.values()),
                'cpu_checks':all(em['cpu']['checks'].values()),'vulkan_checks':all(em['vulkan']['checks'].values())}
        summaries[case]={'checks':checks,'passed':all(checks.values()),'parity':parity,'backend':em}
        if not all(checks.values()):issues.append('checks '+case)
        print(json.dumps({'case':case,'passed':all(checks.values()),'parity':parity}),flush=True)
    gates={};differences={}
    for backend in ('cpu','vulkan'):
        if len(summaries)!=4:gates[backend]={'complete':False};continue
        a=summaries['reversed']['backend'][backend];b=summaries['reversed-492']['backend'][backend];ref=next(x for x in reference['cases'] if x['n']==24 and x['steps']==492);ps=ref['pressure_scale_pa'];qs=ref['flow_scale_m3_s']
        last=lambda s:summaries['reversed-'+str(s)]['backend'][backend]['samples'][-1]
        dp=[abs(last(x)['pressure_difference_pa']-last(y)['pressure_difference_pa'])/ps for x,y in ((492,984),(984,1968))]
        dq=[abs(last(x)['outlet_flow_m3_s']-last(y)['outlet_flow_m3_s'])/qs for x,y in ((492,984),(984,1968))]
        differences[backend]={'pressure':dp,'flow':dq};gates[backend]={'pressure_refinement':b['pressure_error']<a['pressure_error'],'flow_refinement':b['flow_error']<a['flow_error'],
          'pressure_sensitivity':dp[1]<=.02 and dp[1]<=dp[0],'flow_sensitivity':dq[1]<=.02 and dq[1]<=dq[0]}
    checks={'complete':len(rows)==8 and len(summaries)==4 and all(x['passed'] for x in summaries.values()),'gates':all(all(x.values()) for x in gates.values()),
      'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=GIB}
    result={'schema':'pressure-reservoir-vulkan-refinement-v1','passed':all(checks.values()),'checks':checks,'gates':gates,'time_differences':differences,'issues':issues,
       'rows':rows,'summary':summaries,'inputs':inputs,'source_sha256':hashes,'binary_sha256':common.sha(exe),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'gates':gates,'differences':differences}),flush=True)
    return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
