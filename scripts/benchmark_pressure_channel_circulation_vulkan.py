#!/usr/bin/env python3
"""Matched hardware Vulkan/CPU replay of frozen 3D/0D/1D cases."""
import argparse,json,math,shutil,time
from pathlib import Path
import numpy as np
import benchmark_direct_flow as base
import validate_synthetic_shunt as common
from benchmark_pressure_reservoir_gpu import fields
from benchmark_pressure_reservoir_vulkan_refinement import execute
from benchmark_pressure_channel_circulation_refinement import metrics
ROOT=Path('data/direct-flow-validation');PRIOR=ROOT/'pressure-channel-vessel-trace-v1';HOLD=ROOT/'pressure-reservoir-holdout-v3';REF=ROOT/'pressure-channel-circulation-wavefront-reference-v1/results.json';RA=Path('docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json');CASES=(('v128',128,'fine128'),('v512',512,'fine512'))
def main(out):
    start=time.monotonic();deadline=start+1800;out.mkdir(parents=True,exist_ok=False)
    paths=[Path(x) for x in ('HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','Cargo.toml','Cargo.lock','docs/pressure-channel-circulation-vulkan-plan.md','scripts/benchmark_pressure_channel_circulation_vulkan.py','scripts/audit_pressure_channel_circulation_vulkan.py','scripts/benchmark_pressure_reservoir_gpu.py','scripts/benchmark_pressure_reservoir_vulkan_refinement.py','scripts/benchmark_pressure_channel_circulation_refinement.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')]
    for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    old=json.loads((PRIOR/'results.json').read_text());hold=json.loads((HOLD/'results.json').read_text());ref=json.loads(REF.read_text());audit=json.loads(RA.read_text());seed=HOLD/'holdout-24-492'/'initial.f32';holdrow=next(x for x in hold['rows'] if x['name']=='holdout-24-492');rc=next(x for x in ref['cases'] if x['n']==24 and x['steps']==492)
    if not (old['passed'] and hold['passed'] and ref['passed'] and audit['passed'] and audit['reference_sha256']==common.sha(REF) and old['reference_sha256']==common.sha(REF) and common.sha(seed)==holdrow['initial_sha256']):raise RuntimeError('baseline or reference')
    build=common.execute(['cargo','+1.99.0','build','--release','-p','hemo-coupling','--features','pressure-channel-gpu','--example','pressure_channel_circulation_vulkan','--locked','--offline'],out/'build.stdout',out/'build.stderr',deadline)
    if build['exit_code'] or not build['resource_passed']:raise RuntimeError('build')
    exe=out/'fixture';shutil.copy2('target/release/examples/pressure_channel_circulation_vulkan',exe);card=base.card_counters();rows=[];summary={};inputs={};issues=[]
    for case,cells,oldname in CASES:
        oldrow=next(x for x in old['rows'] if x['name']==oldname);oldpath=PRIOR/oldname;oldrep=json.loads((oldpath/'report.json').read_text())
        if not oldrow['passed'] or common.sha(oldpath/'report.json')!=oldrow['report_sha256'] or common.sha(oldpath/'final.f32')!=oldrow['final_sha256']:raise RuntimeError('prior case')
        inputs[case]={'seed_sha256':common.sha(seed),'prior_report_sha256':oldrow['report_sha256'],'prior_final_sha256':oldrow['final_sha256']};group={}
        for backend in ('cpu','vulkan'):
            row=execute(out,exe,case,backend,seed,card,deadline);rows.append(row);group[backend]=row
            if row['status']!='completed':issues.append('run '+row['name'])
        if not all(x['status']=='completed' for x in group.values()):continue
        cpu=group['cpu']['report'];gpu=group['vulkan']['report'];a=cpu['records'];b=gpu['records'];ps=rc['pressure_scale_pa'];qs=rc['flow_scale_m3_s'];em={name:metrics(group[name]['report']['records'],rc) for name in ('cpu','vulkan')}
        pressure=[];channel=[];ports=[]
        for phase in rc['samples']:
            x=a[phase['step']-1];y=b[phase['step']-1];pressure.append(max(abs(x['pressure_pa'][i]-y['pressure_pa'][i]) for i in (0,1))/ps);pressure.append(abs((x['pressure_pa'][0]-x['pressure_pa'][1])-(y['pressure_pa'][0]-y['pressure_pa'][1]))/ps)
            channel.append(max(abs(x[k]-y[k]) for k in ('inlet_outward_nominal_m3_s','outlet_outward_nominal_m3_s'))/qs);ports.append(max(abs(x['ports'][i]['outward_flow_m3_s']-y['ports'][i]['outward_flow_m3_s']) for i in (0,1))/qs)
        h=cpu['spacing_m'];dt=cpu['timestep_s'];scale=1060*(h/dt)**2/3;p,u=fields(out/(case+'-cpu')/'final.f32',24,scale,h/dt);q,v=fields(out/(case+'-vulkan')/'final.f32',24,scale,h/dt)
        parity={'phase_pressure':max(pressure),'phase_channel_flow':max(channel),'phase_vessel_flow':max(ports),'final_channel_pressure':float(np.max(abs(p-q))/ps),'final_channel_velocity_l2':float(np.linalg.norm(u-v)/np.linalg.norm(u)),
          'final_vessel_area':max(abs(x['area_m2']-y['area_m2']) for x,y in zip(cpu['final_cells'],gpu['final_cells']))/9e-6,'final_vessel_flow':max(abs(x['flow_m3_s']-y['flow_m3_s']) for x,y in zip(cpu['final_cells'],gpu['final_cells']))/qs}
        checks={};sources={}
        for name,rep in [('cpu',cpu),('vulkan',gpu)]:
            rec=rep['records'];mass0=rec[0]['channel_initial_mass_kg']+1060*(sum(rep['initial_circuit_volume_m3'])+rep['initial_vessel_volume_m3']);absolute=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);net=math.fsum(x['collision_mass_change_kg'] for x in rec)
            sources[name]={'absolute_kg':absolute,'net_kg':net,'relative':absolute/rep['collision_source_reference_mass_kg']}
            checks[name+'_steps']=len(rec)==492 and all(all(math.isfinite(v) and v>0 for v in x['volume_m3']) and x['channel_maximum_mach']<=.15 and x['pressure_roundtrip_max_pa']<=1e-5 and x['probe_transfer_max_difference_kg']<=1e-13 and abs(x['channel_mass_residual_kg'])/x['channel_initial_mass_kg']<=1e-8 and abs(x['global_mass_residual_kg'])/mass0<=1e-9 and x['network_steps']==10 and x['network_attempts']==10 for x in rec)
            checks[name+'_source']=sources[name]['relative']<=1e-8 and abs(absolute-rep['collision_source_accumulated_kg'])<=1e-23
            checks[name+'_reference']=max(em[name]['pressure_error'],em[name]['channel_flow_error'],em[name]['vessel_flow_error'])<=.05
        checks.update({'cpu_frozen':a==oldrep['records'] and group['cpu']['files']['final.f32']==oldrow['final_sha256'] and group['cpu']['files']['initial.f32']==holdrow['initial_sha256'],
          'parity':all(x<=.01 for x in parity.values()),'same_substeps':all(x['network_substeps_s']==y['network_substeps_s'] and x['network_substeps_s'] is not None for x,y in zip(a,b)),
          'hardware':gpu['backend']['backend']=='Vulkan' and gpu['backend']['device_type'] in ('DiscreteGpu','IntegratedGpu'),'gpu_trials':gpu['timing']['channel_trials']==984,
          'cell_count':len(cpu['final_cells'])==len(gpu['final_cells'])==cells})
        summary[case]={'checks':checks,'passed':all(checks.values()),'parity':parity,'source':sources,'reference':em}
        if not summary[case]['passed']:issues.append('checks '+case)
        print(json.dumps({'case':case,'passed':summary[case]['passed'],'parity':parity}),flush=True)
    checks={'complete':len(rows)==4 and len(summary)==2 and all(x['passed'] for x in summary.values()),'sources':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
    result={'schema':'pressure-channel-circulation-vulkan-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'rows':rows,'summary':summary,'inputs':inputs,'source_sha256':hashes,
      'binary_sha256':common.sha(exe),'prior_campaign_sha256':common.sha(PRIOR/'results.json'),'reference_sha256':common.sha(REF),'reference_audit_sha256':common.sha(RA),'build':build,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues}),flush=True);return result['passed']
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
