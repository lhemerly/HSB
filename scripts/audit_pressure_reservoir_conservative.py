#!/usr/bin/env python3
"""Independently check frozen reference, saved fields, and coupled ledgers."""
import hashlib,json,math,sys
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation')
RUN=ROOT/'pressure-reservoir-conservative-collision-v1'
BASE=ROOT/'pressure-reservoir-initialization-followup-v1'
REF=ROOT/'pressure-reservoir-reference-v1/results.json'
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(4*1024*1024),b''):h.update(b)
    return h.hexdigest()
def audit():
    run=json.loads((RUN/'results.json').read_text());ref=json.loads(REF.read_text()); checks={};metrics={};issues=[]
    baseline=json.loads((BASE/'results.json').read_text());baserows={r['name']:r for r in baseline['rows']}
    checks['baseline_failure_preserved']=not baseline['passed'] and sha(BASE/'results.json')==run['baseline_sha256']
    checks['reference_hash']=sha(REF)==run['reference_sha256'] and ref['passed']
    checks['snapshot_hashes']=all(sha(RUN/'sources'/p)==h for p,h in run['source_sha256'].items())
    checks['binary_hash']=sha(RUN/'pressure-reservoir')==run['binary_sha256']
    cases={(r['n'],r['steps']):r for r in ref['cases']};H=.004;rho=1060.;nu=.004/rho;C=5e-7
    eigen_p=eigen_q=0.;condition=0.;ledger=0.;pressure=0.;volume=0.;mass=0.;initial_p=0.;initial_u=0.;sample_error=0.
    global_relative=channel_relative=roundtrip=mach=probe=boundary_error=0.; measured={}
    collision_ratio=total_drift_residual=paired_error=0.; sources={}
    w=np.array([1/3]+[1/18]*6+[1/36]*12,dtype=np.float32).astype(np.float64)
    directions=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
        [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
        [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]],dtype=np.float64)
    oldrun=ROOT/'pressure-reservoir-coupling-v1';old=json.loads((oldrun/'results.json').read_text())
    seed=ROOT/'pressure-boundary-v2/channel-16-1452/initial.f32'
    oldsource=json.loads((ROOT/'pressure-boundary-v2/results.json').read_text())
    oldrow=next(x for x in oldsource['runs'] if x['name']=='channel-16-1452')
    raw=np.fromfile(seed,dtype='<f4').astype('f8').reshape(16,16,16,19);density=(raw+w).sum(-1)
    spacing=H/16;dt=.2/1452;scale=rho*(spacing/dt)**2/3;pin=50*15*spacing
    old_errors=[float(np.mean((density[:,:,0]-1)*scale-pin)),float(np.mean((density[:,:,-1]-1)*scale+pin))]
    weight_offset=float((w.sum()-1)*scale)
    checks['archived_initial_failure']=not old['passed'] and sha(seed)==oldrow['files']['initial.f32'] and \
        'initial channel-reservoir pressure mismatch' in (oldrun/'coupled-16-1452.stderr').read_text() and \
        min(old_errors)>1e-5 and max(abs(e-weight_offset) for e in old_errors)<1e-8
    for case in ref['cases']:
        m=np.arange(1,128,2,dtype=np.float64);L=case['length_m'];lam=nu*(m*np.pi/H)**2;gain=4/(m*np.pi*rho*L);coeff=2*H**2/(m*np.pi)
        A=np.zeros((65,65));A[:-1,:-1]=-np.diag(lam);A[:-1,-1]=gain;A[-1,:-1]=-2*coeff/C
        y=np.zeros(65);y[-1]=100*L;e,v=np.linalg.eig(A);weights=np.linalg.solve(v,y);condition=max(condition,float(np.linalg.cond(v)))
        def evolve(t):return v@(np.exp(e*t)*weights)
        for ph in case['modes_64_steps_32000']:
            ep=evolve(ph['time_s']);eq=evolve(ph['midpoint_s'])
            eigen_p=max(eigen_p,float(abs(ep[-1]-ph['pressure_difference_pa'])/case['initial_pressure_difference_pa']))
            eigen_q=max(eigen_q,float(abs(coeff@eq[:-1]-ph['midpoint_flow_m3_s'])/case['reference_flow_scale_m3_s']))
    checks['reference_eigendecomposition']=eigen_p<1e-8 and eigen_q<1e-8 and condition<100
    for row in run['rows']:
        name=row['name'];target=RUN/name
        if not row.get('passed'):
            issues.append('incomplete '+name);continue
        for f,key in [('report.json','report_sha256'),('initial.f32','initial_sha256'),('final.f32','final_sha256')]:
            if sha(target/f)!=row[key]:issues.append('hash '+name+'/'+f)
        report=json.loads((target/'report.json').read_text());n=report['n'];steps=report['steps'];h=report['spacing_m'];dt=report['timestep_s'];scale=rho*(h/dt)**2/3
        prev=report['initial_volume_m3']; recs=report['records'];case=cases[n,steps];ps=case['initial_pressure_difference_pa'];qs=case['reference_flow_scale_m3_s']
        basepath=BASE/name/'report.json';baseinit=BASE/name/'initial.f32';base=baserows[name]
        if sha(basepath)!=base['report_sha256'] or sha(baseinit)!=base['initial_sha256'] or sha(target/'initial.f32')!=base['initial_sha256'] or report['collision_mode']!='RestMassCorrection':issues.append('baseline '+name)
        oldrecords=json.loads(basepath.read_text())['records']
        total0=recs[0]['channel_initial_mass_kg']+rho*sum(prev)
        for j,rec in enumerate(recs):
            vols=rec['volume_m3'];p=rec['pressure_pa'];xf=[rec['inlet_outward_mass_kg'],rec['outlet_outward_mass_kg']]
            volume=max(volume,max(abs(vols[k]-prev[k]-xf[k]/rho) for k in (0,1)))
            pressure=max(pressure,max(abs(p[k]-(vols[k]-1e-4)/C) for k in (0,1)))
            dm=rec['channel_final_mass_kg']-rec['channel_initial_mass_kg'];collision=rec['collision_mass_change_kg']
            gl=dm+rho*((vols[0]-prev[0])+(vols[1]-prev[1]))-collision
            cl=dm+sum(xf)-collision
            ledger=max(ledger,abs(gl-rec['global_mass_residual_kg']),abs(cl-rec['channel_mass_residual_kg']))
            global_relative=max(global_relative,abs(gl)/total0)
            channel_relative=max(channel_relative,abs(cl)/rec['channel_initial_mass_kg'])
            roundtrip=max(roundtrip,rec['pressure_roundtrip_max_pa']);mach=max(mach,rec['channel_maximum_mach'])
            probe=max(probe,rec['probe_transfer_max_difference_kg'])
            if not all(math.isfinite(v) and v>0 for v in vols):issues.append('invalid volume '+name)
            if j and abs(rec['channel_initial_mass_kg']-recs[j-1]['channel_final_mass_kg'])>1e-15:issues.append('channel continuity '+name)
            if abs(rec['time_s']-(j+1)*dt)>1e-12:issues.append('time '+name)
            prev=vols
        corrected=math.fsum(x['collision_mass_change_kg'] for x in recs);legacy=math.fsum(x['collision_mass_change_kg'] for x in oldrecords)
        ratio=abs(corrected)/abs(legacy) if legacy else (0. if corrected==0 else float('inf'));collision_ratio=max(collision_ratio,ratio)
        drift=recs[-1]['channel_final_mass_kg']+rho*sum(recs[-1]['volume_m3'])-total0
        total_drift_residual=max(total_drift_residual,abs(drift-corrected));sources[name]={'legacy_kg':legacy,'corrected_kg':corrected,'uncorrected_total_drift_kg':drift}
        if abs(corrected-row['metrics']['corrected_collision_kg'])>1e-24 or abs(legacy-row['metrics']['legacy_collision_kg'])>1e-24:issues.append('collision metric '+name)
        for ph in case['modes_64_steps_32000']:
            k=ph['step']-1;a=recs[k];b=oldrecords[k]
            pp=abs((a['pressure_pa'][0]-a['pressure_pa'][1])-(b['pressure_pa'][0]-b['pressure_pa'][1]))/ps
            qq=max(abs(a[x]-b[x])/qs for x in ('inlet_outward_nominal_m3_s','outlet_outward_nominal_m3_s'))
            paired_error=max(paired_error,pp,qq)
        for filename,index in [('initial.f32',0),('final.f32',-1)]:
            a=np.fromfile(target/filename,dtype='<f4').astype('f8').reshape(n,n,n,19);dens=(a+w).sum(axis=-1);observed=float(dens[:,:,1:-1].sum()*rho*h**3)
            expected=recs[index]['channel_initial_mass_kg' if index==0 else 'channel_final_mass_kg'];mass=max(mass,abs(observed-expected))
            if index==0:
                p=50*(n-1)*h*(1-2*np.arange(n)/(n-1));initial_p=max(initial_p,float(np.max(abs((dens-1)*scale-p[None,None,:]))))
                momentum=a@directions
                initial_u=max(initial_u,float(np.max(abs(momentum/dens[...,None]*h/dt))))
            else:
                actual=(dens-1)*scale
                boundary_error=max(boundary_error,float(np.max(abs(actual[:,:,0]-recs[-1]['pressure_pa'][0]))),
                    float(np.max(abs(actual[:,:,-1]-recs[-1]['pressure_pa'][1]))))
        pe=[];qe=[]
        for ph in case['modes_64_steps_32000']:
            rec=recs[ph['step']-1];pd=rec['pressure_pa'][0]-rec['pressure_pa'][1];qin=-rec['inlet_outward_nominal_m3_s'];qout=rec['outlet_outward_nominal_m3_s']
            pe.append(abs(pd-ph['pressure_difference_pa'])/ps);qe.append(max(abs(qin-ph['midpoint_flow_m3_s']),abs(qout-ph['midpoint_flow_m3_s']))/qs)
        sample_error=max(sample_error,abs(max(pe)-row['metrics']['maximum_pressure_error']),abs(max(qe)-row['metrics']['maximum_flow_error']))
        last=recs[-1];measured[n,steps]={'p':max(pe),'q':max(qe),'final_p':last['pressure_pa'][0]-last['pressure_pa'][1],
            'final_q':last['outlet_outward_nominal_m3_s']}
    if len(measured)==5:
        rp=[measured[k]['p'] for k in ((8,91),(16,363),(32,1450))];rq=[measured[k]['q'] for k in ((8,91),(16,363),(32,1450))]
        pscale=cases[16,363]['initial_pressure_difference_pa'];qscale=cases[16,363]['reference_flow_scale_m3_s']
        dp=[abs(measured[16,a]['final_p']-measured[16,b]['final_p'])/pscale for a,b in ((363,726),(726,1452))]
        dq=[abs(measured[16,a]['final_q']-measured[16,b]['final_q'])/qscale for a,b in ((363,726),(726,1452))]
        gates={'fine_accuracy':rp[-1]<=.1 and rq[-1]<=.1,'pressure_refinement':rp[0]>rp[1]>rp[2],
            'flow_refinement':rq[0]>rq[1]>rq[2], 'pressure_sensitivity':dp[1]<=.02 and dp[1]<=dp[0],
            'flow_sensitivity':dq[1]<=.02 and dq[1]<=dq[0]}
    else:gates={'complete':False}
    checks.update({'all_runs_present':len(run['rows'])==5 and all(r.get('passed') for r in run['rows']),
      'ledger':ledger<1e-15,'volume':volume<1e-18,'pressure':pressure<1e-10,'field_mass':mass<1e-15,
      'initial_fields':initial_p<=1e-5 and initial_u<=1e-12,'reference_samples':sample_error<1e-12,'hashes':not issues,
      'step_limits':global_relative<=1e-9 and channel_relative<=1e-8 and roundtrip<=1e-5 and mach<=.15 and probe<=1e-13,
      'final_boundary_pressure':boundary_error<=1e-5,'collision_reduction':collision_ratio<=.1,'uncorrected_total_budget':total_drift_residual<1e-13,'paired_legacy':paired_error<=.01,'gate_verdict_reproduced':gates==run['gates'] and run['passed']==all(run['checks'].values())})
    metrics.update({'eigen_pressure_normalized':eigen_p,'eigen_flow_normalized':eigen_q,'eigenvector_condition':condition,
      'max_ledger_disagreement_kg':ledger,'max_volume_disagreement_m3':volume,'max_pressure_disagreement_pa':pressure,
      'max_saved_field_mass_disagreement_kg':mass,'max_initial_pressure_error_pa':initial_p,'max_initial_velocity_m_s':initial_u,'max_sample_disagreement':sample_error,
      'max_global_mass_relative':global_relative,'max_channel_mass_relative':channel_relative,'max_pressure_roundtrip_pa':roundtrip,
      'max_mach':mach,'max_probe_transfer_difference_kg':probe,'max_final_boundary_pressure_error_pa':boundary_error,
      'max_cumulative_collision_ratio':collision_ratio,'max_total_drift_minus_collision_kg':total_drift_residual,'max_paired_difference_normalized':paired_error,'collision_sources':sources})
    metrics['archived_initial_boundary_errors_pa']=old_errors;metrics['f32_weight_offset_pa']=weight_offset
    out={'schema':'pressure-reservoir-conservative-collision-audit-v1','passed':all(checks.values()),'checks':checks,'metrics':metrics,'issues':issues,
       'recomputed_campaign_gates':gates,'reference_sha256':sha(REF),'campaign_sha256':sha(RUN/'results.json'),
       'audit_script_sha256':sha(Path(__file__)),'original_campaign_failed':True,'clinical_acceptance':False}
    p=Path('docs/evidence/pressure-reservoir-conservative-collision-audit.json');p.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2));return out['passed']
if __name__=='__main__':sys.exit(0 if audit() else 2)
