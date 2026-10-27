#!/usr/bin/env python3
"""Independently reconstruct the frozen refinement study from saved fields and ledgers."""
import hashlib,json,math
from pathlib import Path
import numpy as np
ROOT=Path('data/direct-flow-validation');RUN=ROOT/'pressure-reservoir-vulkan-refinement-v1';OLD=ROOT/'pressure-reservoir-holdout-v3';REF=ROOT/'pressure-reservoir-holdout-reference-v1/results.json'
CASES=(('reversed',12,123),('reversed-492',24,492),('reversed-984',24,984),('reversed-1968',24,1968))
W=np.array([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')
D=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def main():
    run=json.loads((RUN/'results.json').read_text());old=json.loads((OLD/'results.json').read_text());reference=json.loads(REF.read_text());rows={r['name']:r for r in run['rows']};issues=[]
    checks={'source_snapshot':all(sha(RUN/'sources'/p)==h for p,h in run['source_sha256'].items()),'current_sources':all(sha(Path(p))==h for p,h in run['source_sha256'].items()),'binary':sha(RUN/'fixture')==run['binary_sha256'],
      'build':run['build']['exit_code']==0 and run['build']['resource_passed'],'reference_frozen':reference['passed'] and sha(REF)==old['reference_sha256'],'all_runs_recorded':len(rows)==8}
    peak={'ledger_kg':0.,'volume_m3':0.,'pressure_pa':0.,'field_mass_kg':0.,'source_relative':0.,'ref_pressure':0.,'ref_flow':0.,'reference_condition':0.};metrics={}
    for case,n,steps in CASES:
        key=f'holdout-{n}-{steps}';prev=OLD/key;prior=next(r for r in old['rows'] if r['name']==key);ref=next(r for r in reference['cases'] if (r['n'],r['steps'])==(n,steps));ps=ref['pressure_scale_pa'];qs=ref['flow_scale_m3_s'];info=run['inputs'][case]
        if sha(OLD/'results.json')!=info['prior_campaign_sha256'] or sha(REF)!=info['reference_sha256'] or sha(prev/'initial.f32')!=prior['initial_sha256'] or sha(prev/'report.json')!=prior['report_sha256']:issues.append('prior '+case)
        # Independent matrix exponential for the modal channel and compliant reservoirs.
        modes=np.arange(1,128,2,dtype='f8');L=ref['length_m'];lam=(.004/1060)*(modes*np.pi/.0036)**2;gain=4/(modes*np.pi*1060*L);coeff=2*.0036**2/(modes*np.pi);A=np.zeros((65,65));A[:-1,:-1]=-np.diag(lam);A[:-1,-1]=gain;A[-1,:-1]=-(1/3.5e-7+1/7.5e-7)*coeff;y=np.zeros(65);y[-1]=-140*L;e,v=np.linalg.eig(A);z=np.linalg.solve(v,y);peak['reference_condition']=max(peak['reference_condition'],float(np.linalg.cond(v)))
        for phase in ref['modes_64_steps_32000']:
            p=v@(np.exp(e*phase['time_s'])*z);q=v@(np.exp(e*phase['midpoint_s'])*z)
            peak['ref_pressure']=max(peak['ref_pressure'],float(abs(p[-1]-phase['pressure_difference_pa'])/ps));peak['ref_flow']=max(peak['ref_flow'],float(abs(coeff@q[:-1]-phase['midpoint_flow_m3_s'])/qs))
        reports={};fields={};mm={}
        for backend in ('cpu','vulkan'):
            name=case+'-'+backend;row=rows.get(name);path=RUN/name
            if row is None or row['status']!='completed' or not row['resource_passed']:
                issues.append('incomplete '+name);continue
            report=json.loads((path/'report.json').read_text());reports[backend]=report
            if report!=row['report'] or any(sha(path/f)!=h for f,h in row['files'].items()) or sha(path/'initial.f32')!=prior['initial_sha256']:issues.append('file hash '+name)
            if sha(RUN/(name+'.stdout'))!=row['stdout_sha256'] or sha(RUN/(name+'.stderr'))!=row['stderr_sha256']:issues.append('logs '+name)
            if row['wall_s']>120 or row['peak_rss_kib']>2*1024**2 or row['timed_out'] or row['headroom_violation'] or row['rss_violation']:issues.append('limits '+name)
            if backend=='vulkan' and (row['vram_samples']<=0 or row['total_vram_bytes']-row['peak_vram_bytes']<1024**3 or report['timing']['max_gpu_buffer_bytes']>128*1024**2 or report['backend']['backend']!='Vulkan' or report['backend']['device_type'] not in ('DiscreteGpu','IntegratedGpu') or report['timing']['channel_trials']!=2*steps):issues.append('gpu '+name)
            rec=report['records'];volumes=report['initial_volume_m3'];cs=report['compliance_m3_pa'];rho=report['density_kg_m3'];h=report['spacing_m'];dt=report['timestep_s'];total0=rec[0]['channel_initial_mass_kg']+rho*sum(volumes)
            if len(rec)!=steps or cs!=[3.5e-7,7.5e-7] or rho!=1060.:issues.append('contract '+name)
            for i,x in enumerate(rec):
                vv=x['volume_m3'];p=x['pressure_pa'];flows=[x['inlet_outward_mass_kg'],x['outlet_outward_mass_kg']];dm=x['channel_final_mass_kg']-x['channel_initial_mass_kg'];c=x['collision_mass_change_kg'];gl=dm+rho*sum(vv[k]-volumes[k] for k in (0,1))-c;ch=dm+sum(flows)-c
                peak['ledger_kg']=max(peak['ledger_kg'],abs(gl-x['global_mass_residual_kg']),abs(ch-x['channel_mass_residual_kg']));peak['volume_m3']=max(peak['volume_m3'],max(abs(vv[k]-volumes[k]-flows[k]/rho) for k in (0,1)));peak['pressure_pa']=max(peak['pressure_pa'],max(abs(p[k]-(vv[k]-1e-4)/cs[k]) for k in (0,1)))
                if not all(math.isfinite(z) and z>0 for z in vv) or abs(gl)/total0>1e-9 or abs(ch)/x['channel_initial_mass_kg']>1e-8 or x['pressure_roundtrip_max_pa']>1e-5 or x['probe_transfer_max_difference_kg']>1e-13 or x['channel_maximum_mach']>.15 or (i and abs(x['channel_initial_mass_kg']-rec[i-1]['channel_final_mass_kg'])>1e-15):issues.append('ledger '+name);break
                volumes=vv
            source=math.fsum(abs(x['collision_mass_change_kg']) for x in rec);net=math.fsum(x['collision_mass_change_kg'] for x in rec);rel=source/report['collision_source_reference_mass_kg'];peak['source_relative']=max(peak['source_relative'],rel)
            if rel>1e-8 or abs(net)/rec[0]['channel_initial_mass_kg']>1e-8 or abs(source-report['collision_source_accumulated_kg'])>1e-23:issues.append('budget '+name)
            for filename,index in (('initial.f32',0),('final.f32',-1)):
                f=np.fromfile(path/filename,dtype='<f4').astype('f8').reshape(n,n,n,19)+W;density=f.sum(-1);velocity=(f@D)/density[...,None]*(h/dt);pressure=(density-1)*rho*(h/dt)**2/3
                mass=float(density[:,:,1:-1].sum()*rho*h**3);target=rec[index]['channel_initial_mass_kg' if index==0 else 'channel_final_mass_kg'];peak['field_mass_kg']=max(peak['field_mass_kg'],abs(mass-target))
                if not np.all(np.isfinite(f)) or not np.all(f>0):issues.append('population '+name)
                if index==-1:fields[backend]=(pressure[:,:,1:-1],velocity[:,:,1:-1,:])
            samples=[]
            for ph in ref['modes_64_steps_32000']:
                x=rec[ph['step']-1];lp,rp=x['pressure_pa'];samples.append({'p':[lp,rp,lp-rp],'pr':[ph['left_pressure_pa'],ph['right_pressure_pa'],ph['pressure_difference_pa']],'q':[-x['inlet_outward_nominal_m3_s'],x['outlet_outward_nominal_m3_s']],'qr':ph['midpoint_flow_m3_s']})
            ep=max(max(abs(x['p'][k]-x['pr'][k]) for k in range(3))/ps for x in samples);eq=max(max(abs(q-x['qr']) for q in x['q'])/qs for x in samples)
            if ep>.1 or eq>.1 or not all(q<0 for q in samples[-1]['q']) or samples[-1]['qr']>=0:issues.append('reference '+name)
            mm[backend]={'pressure_error':ep,'flow_error':eq,'samples':samples,'absolute_source_kg':source,'net_source_kg':net}
            if case in run['summary']:
                saved=run['summary'][case]['backend'][backend]
                if abs(ep-saved['pressure_error'])>1e-12 or abs(eq-saved['flow_error'])>1e-12:issues.append('reported metric '+name)
        if len(reports)!=2:continue
        cpu=reports['cpu'];gpu=reports['vulkan'];phases=ref['modes_64_steps_32000'];pc,uc=fields['cpu'];pg,ug=fields['vulkan']
        parity={'phase_pressure':max(max(abs(mm['cpu']['samples'][i]['p'][k]-mm['vulkan']['samples'][i]['p'][k]) for k in range(3))/ps for i in range(len(phases))),
          'phase_flow':max(max(abs(mm['cpu']['samples'][i]['q'][k]-mm['vulkan']['samples'][i]['q'][k]) for k in range(2))/qs for i in range(len(phases))),
          'final_pressure':float(np.max(abs(pc-pg))/ps),'final_velocity_l2':float(np.linalg.norm(uc-ug)/np.linalg.norm(uc))}
        if any(x>.01 for x in parity.values()) or case not in run['summary'] or any(abs(x-run['summary'][case]['parity'][k])>1e-12 for k,x in parity.items()):issues.append('parity '+case)
        if cpu['records']!=json.loads((prev/'report.json').read_text())['records'] or sha(RUN/(case+'-cpu')/'final.f32')!=prior['final_sha256']:issues.append('frozen CPU '+case)
        metrics[case]={'backend':mm,'parity':parity}
    gates={};diff={}
    for backend in ('cpu','vulkan'):
        if len(metrics)!=4:gates[backend]={'complete':False};continue
        a=metrics['reversed']['backend'][backend];b=metrics['reversed-492']['backend'][backend];ref=next(r for r in reference['cases'] if (r['n'],r['steps'])==(24,492));ps=ref['pressure_scale_pa'];qs=ref['flow_scale_m3_s']
        last=lambda s:metrics['reversed-'+str(s)]['backend'][backend]['samples'][-1]
        dp=[abs(last(x)['p'][2]-last(y)['p'][2])/ps for x,y in ((492,984),(984,1968))];dq=[abs(last(x)['q'][1]-last(y)['q'][1])/qs for x,y in ((492,984),(984,1968))]
        diff[backend]={'pressure':dp,'flow':dq};gates[backend]={'pressure_refinement':b['pressure_error']<a['pressure_error'],'flow_refinement':b['flow_error']<a['flow_error'],'pressure_sensitivity':dp[1]<=.02 and dp[1]<=dp[0],'flow_sensitivity':dq[1]<=.02 and dq[1]<=dq[0]}
        if gates[backend]!=run['gates'][backend] or any(abs(diff[backend][k][i]-run['time_differences'][backend][k][i])>1e-12 for k in ('pressure','flow') for i in (0,1)):issues.append('reported gates '+backend)
    checks.update({'complete':len(metrics)==4,'no_issues':not issues,'ledger':peak['ledger_kg']<1e-15,'volume':peak['volume_m3']<1e-18,'pressure':peak['pressure_pa']<1e-10,'field_mass':peak['field_mass_kg']<1e-15,
      'source_budget':peak['source_relative']<=1e-8,'matrix_reference':peak['ref_pressure']<1e-8 and peak['ref_flow']<1e-8 and peak['reference_condition']<100,
      'gates':all(all(v.values()) for v in gates.values()),'campaign_passed':run['passed']})
    result={'schema':'pressure-reservoir-vulkan-refinement-audit-v1','passed':all(checks.values()),'checks':checks,'issues':issues,'peak':peak,'metrics':metrics,'gates':gates,'time_differences':diff,
      'campaign_sha256':sha(RUN/'results.json'),'audit_script_sha256':sha(Path(__file__)),'clinical_acceptance':False}
    Path('docs/evidence/pressure-reservoir-vulkan-refinement-audit.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks,'issues':issues,'peak':peak,'gates':gates,'differences':diff},indent=2));return result['passed']
if __name__=='__main__':raise SystemExit(0 if main() else 2)
