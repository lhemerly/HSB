#!/usr/bin/env python3
"""Audit adaptive checkpoint decisions and final fields against fixed runs."""
import argparse
import hashlib
import json
import resource
import time
from pathlib import Path

import numpy as np
import audit_density_relaxed_init as analytic
import audit_mixed_flow_reference as sampling

HELD=Path('data/direct-flow-validation/density-relaxed-holdout-v1')
HELD_AUDIT=Path('data/direct-flow-validation/density-relaxed-holdout-audit-v3.json')
ORIG=Path('data/direct-flow-validation/density-relaxed-init-v2')
ORIG_AUDIT=Path('data/direct-flow-validation/density-relaxed-init-audit-v2.json')
BASE=Path('data/direct-flow-validation/beltrami-v1')
REF=Path('data/direct-flow-validation/density-holdout-reference-v1')
CASES=[('holdout',12,41),('holdout',24,164),('holdout',48,653),('holdout',24,328),('holdout',24,656),
       ('beltrami',8,23),('beltrami',16,91),('beltrami',32,363)]
H=.004


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def audit(root):
    start=time.monotonic();report=json.loads((root/'results.json').read_text());contract=json.loads((root/'contract.json').read_text());held=json.loads((HELD/'results.json').read_text());original=json.loads((ORIG/'results.json').read_text());issues=[];rows=[];metrics={};arrays={}
    if not report['completed'] or report['contract_sha256']!=sha(root/'contract.json'):issues.append('campaign or contract')
    for key,path in [('holdout_results_sha256',HELD/'results.json'),('holdout_audit_sha256',HELD_AUDIT),('original_results_sha256',ORIG/'results.json'),('original_audit_sha256',ORIG_AUDIT),('reference_results_sha256',REF/'results.json')]:
        if contract[key]!=sha(path):issues.append('archive '+str(path))
    for p,h in report['source_sha256'].items():
        if sha(root/'sources'/p)!=h or sha(Path(p))!=h:issues.append('source '+p)
    if sha(root/'seed-executable')!=contract['seed_binary_sha256']:issues.append('initializer binary')
    for family,h in contract['engine_sha256'].items():
        if sha(root/(family+'-voxel-executable'))!=h:issues.append('solver binary '+family)
    rawv=np.fromfile(REF/'ref-72-40/velocity.f64',dtype='<f8').reshape(72,72,72,3);rawp=np.fromfile(REF/'ref-72-40/pressure.f64',dtype='<f8').reshape(72,72,72)
    refs={}
    for n in (12,24,48):refs[('holdout',n)]=(sampling.sample_centers(rawv,n)[0],sampling.sample_centers(rawp,n)[0])
    for n in (8,16,32):refs[('beltrami',n)]=analytic.exact(n)
    for family,n,s in CASES:
        label=f'{family}-{n}-{s}';duration=.04 if family=='holdout' else .05;info=report['seeds'][label];folder=root/('seed-'+label);job=info['job'];r=job['report']
        source=HELD/f'standard-{n}-{s}/equilibrium.f32' if family=='holdout' else BASE/f'beltrami-{n}-{s}-cpu/initial.f32'
        fixed=HELD/f'relaxed-{n}-{s}-full/initial.f32' if family=='holdout' else ORIG/f'seed-{n}-{s}-full/initial.f32'
        if sha(source)!=info['input_sha256'] or sha(fixed)!=info['fixed_seed_sha256']:issues.append('input hash '+label)
        for file,digest in job['output_sha256'].items():
            if sha(folder/file)!=digest:issues.append('seed file '+label+'/'+file)
        shape=(n,n,n,19);base=np.fromfile(source,dtype='<f4').reshape(shape).astype('f8');final=np.fromfile(folder/'final.f64',dtype='<f8').reshape(shape)
        prev=np.fromfile(folder/'checkpoint.f64',dtype='<f8').reshape(shape);prevprev=np.fromfile(folder/'previous-checkpoint.f64',dtype='<f8').reshape(shape)
        rounded=np.fromfile(folder/'initial.f32',dtype='<f4').reshape(shape)
        last=float(np.linalg.norm(final-prev)/np.linalg.norm(final-base));before=float(np.linalg.norm(prev-prevprev)/np.linalg.norm(prev-base))
        recorded=r['checkpoint_ratios'];seq=[z['ratio'] for z in recorded];first=next((i for i in range(1,len(seq)) if seq[i] is not None and seq[i-1] is not None and max(seq[i],seq[i-1])<=1e-5),None)
        decision=((r['stop_reason']=='converged' and first==len(seq)-1) or (r['stop_reason']=='fixed_fallback' and first is None and r['iterations_completed']==2*n*n))
        if len(seq)<2 or abs(last-seq[-1])>1e-12 or abs(before-seq[-2])>1e-12 or not decision or not np.array_equal(final.astype('<f4'),rounded):issues.append('checkpoint '+label)
        rho0,j0=analytic.moments(base);rho,j=analytic.moments(final);rr,jj=analytic.moments(rounded.astype('f8'));u0=j0/rho0[...,None]
        before_u=float(np.max(np.abs(j/rho[...,None]-u0)));after_u=float(np.max(np.abs(jj/rr[...,None]-u0)));mass=float(abs(np.mean(rho)/np.mean(rho0)-1.))
        if before_u>1e-12 or after_u>2e-7 or mass>1e-12 or not np.isfinite(final).all() or np.min(final)<=0:issues.append('seed moments '+label)
        vr,pr=refs[(family,n)];vn=np.linalg.norm(vr);pn=np.linalg.norm(pr);case='mixed' if family=='holdout' else 'taylor';fixed_root=HELD/'relaxed' if family=='holdout' else ORIG
        for backend in ('cpu','vulkan'):
            run=next(x for x in report['runs'] if x['family']==family and x['name']==f'{case}-{n}-{s}-{backend}')
            output=root/family/run['name'];fixed_output=fixed_root/run['name']
            if run['status']!='completed' or not run['resource_passed'] or run['initial_sha256']!=sha(folder/'initial.f32'):issues.append('run '+label)
            for file,digest in run['output_sha256'].items():
                if sha(output/file)!=digest:issues.append('output '+label+'/'+file)
            fixed_run=next(x for x in (held['runs'] if family=='holdout' else original['runs']) if x['name']==run['name'] and (family!='holdout' or x['variant']=='relaxed'))
            for file,digest in fixed_run['output_sha256'].items():
                if sha(fixed_output/file)!=digest:issues.append('fixed output '+label+'/'+file)
            density=np.fromfile(output/'density.f64',dtype='<f8').reshape(n,n,n);v=np.fromfile(output/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            d_fixed=np.fromfile(fixed_output/'density.f64',dtype='<f8').reshape(n,n,n);v_fixed=np.fromfile(fixed_output/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
            factor=(H/n/(duration/s))**2/3;p=factor*(density-density.mean());p_fixed=factor*(d_fixed-d_fixed.mean())
            ve=float(np.linalg.norm(v-vr)/vn);pe=float(np.linalg.norm(p-pr)/pn);vd=float(np.linalg.norm(v-v_fixed)/vn);pd=float(np.linalg.norm(p-p_fixed)/pn)
            saved=report['metrics'][label+'-'+backend]
            if max(abs(ve-saved['velocity_error']),abs(pe-saved['pressure_error']),abs(vd-saved['velocity_vs_fixed']),abs(pd-saved['pressure_vs_fixed']))>1e-12:issues.append('metrics '+label+'-'+backend)
            if vd>.001 or pd>.005:issues.append('fixed comparison '+label+'-'+backend)
            metrics[label+'-'+backend]=(ve,pe,vd,pd);arrays[label+'-'+backend]=(v,p)
        rows.append({'case':label,'iterations':r['iterations_completed'],'reason':r['stop_reason'],'last_ratio':last,'previous_ratio':before,
                     'velocity_before':before_u,'velocity_after':after_u,'relative_mean_mass_error':mass})
        print(json.dumps(rows[-1]),flush=True)
    fixed=report['fixed_job'];matched=root/'matched-fixed-48'
    for name in ('initial.f32','final.f64','halfway.f64'):
        if sha(matched/name)!=sha(HELD/'relaxed-48-653-full'/name):issues.append('matched fixed replay '+name)
    if fixed['exit_code']!=0 or not fixed['resource_passed']:issues.append('fixed timing run')
    speed=fixed['wall_s']/report['seeds']['holdout-48-653']['job']['wall_s']
    if abs(speed-report['speed_ratio_48'])>1e-12:issues.append('speed ratio')
    audited_gates={}
    for family,cases in [('holdout',[(12,41),(24,164),(48,653)]),('beltrami',[(8,23),(16,91),(32,363)])]:
        for backend in ('cpu','vulkan'):
            ps=[metrics[f'{family}-{n}-{s}-{backend}'][1] for n,s in cases];gate=ps[0]>ps[1]>ps[2]
            if gate!=report['gates'][family+'-'+backend]['pressure_refinement']:issues.append('pressure gate '+family+'-'+backend)
            vs=[metrics[f'{family}-{n}-{s}-{backend}'][0] for n,s in cases]
            velocity_gate=vs[0]>vs[1]>vs[2] and vs[0]/vs[1]>=1.25 and vs[1]/vs[2]>=1.25
            fine_n,fine_s=cases[-1];v=arrays[f'{family}-{fine_n}-{fine_s}-{backend}'][0];dx=H/fine_n
            divergence=sum((np.roll(v[...,axis],-1,axis=2-axis)-np.roll(v[...,axis],1,axis=2-axis))/(2*dx) for axis in range(3))
            div=float(H*np.sqrt(np.mean(divergence*divergence))/np.sqrt(np.mean(np.sum(v*v,axis=-1))))
            fine_gate=vs[-1]<=.05 and ps[-1]<=.2 and div<=.05
            expected=report['gates'][family+'-'+backend]
            if velocity_gate!=expected['velocity_refinement'] or fine_gate!=expected['fine_accuracy']:issues.append('velocity or fine gate '+family+'-'+backend)
            entry={'pressure_refinement':gate,'velocity_refinement':velocity_gate,'fine_accuracy':fine_gate,'fine_divergence':div}
            if family=='holdout':
                vr,pr=refs[(family,24)];timed=[arrays[f'holdout-24-{s}-{backend}'] for s in (164,328,656)]
                vd=[float(np.linalg.norm(timed[i][0]-timed[i+1][0])/np.linalg.norm(vr)) for i in (0,1)]
                pd=[float(np.linalg.norm(timed[i][1]-timed[i+1][1])/np.linalg.norm(pr)) for i in (0,1)]
                vtime=vd[1]<=.02 and vd[1]<=vd[0];ptime=pd[1]<=.05 and pd[1]<=pd[0]
                improvement=ps[-1]<=held['metrics'][f'equilibrium-48-653-{backend}']['pressure_error']
                if vtime!=expected['velocity_sensitivity'] or ptime!=expected['pressure_sensitivity'] or improvement!=expected['fine_pressure_no_worse_than_control']:issues.append('holdout gates '+backend)
                entry.update({'velocity_sensitivity':vtime,'pressure_sensitivity':ptime,'fine_pressure_no_worse_than_control':improvement,'velocity_time_differences':vd,'pressure_time_differences':pd})
            audited_gates[family+'-'+backend]=entry
    for family,n,s in CASES:
        label=f'{family}-{n}-{s}';vr,pr=refs[(family,n)];cpu=arrays[label+'-cpu'];gpu=arrays[label+'-vulkan']
        vd=float(np.linalg.norm(cpu[0]-gpu[0])/np.linalg.norm(vr));vmax=float(np.max(np.abs(cpu[0]-gpu[0])));pd=float(np.linalg.norm(cpu[1]-gpu[1])/np.linalg.norm(pr))
        saved=report['parity'][label]
        if max(abs(vd-saved['velocity_relative']),abs(vmax-saved['velocity_max_m_s']),abs(pd-saved['pressure_relative']))>1e-12:issues.append('backend parity '+label)
        if vd>.005 or vmax>1e-4 or (family=='holdout' and pd>.01):issues.append('backend tolerance '+label)
    elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {'schema':'adaptive-lattice-init-audit-v1','passed':not issues and len(rows)==8 and elapsed<=120 and rss<=2*1024*1024,
      'issues':issues,'results_sha256':sha(root/'results.json'),'audit_script_sha256':sha(Path(__file__)),'cases':rows,'audited_gates':audited_gates,'speed_ratio_48':speed,
      'elapsed_s':elapsed,'peak_rss_kib':rss,'original_beltrami_still_failed':True,'clinical_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--input',required=True,type=Path);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    result=audit(a.input)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues'],'speed_ratio_48':result['speed_ratio_48']}),flush=True)
    raise SystemExit(0 if result['passed'] else 2)
