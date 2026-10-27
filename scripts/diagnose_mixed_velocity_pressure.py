#!/usr/bin/env python3
"""Challenge periodic velocity-derived pressure on frozen mixed-flow fields."""
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import resource
import subprocess
import sys
import time

import numpy as np
from audit_mixed_flow_reference import sample_centers
from audit_mixed_flow_lattice import direct_dft
from direct_mixed_velocity_pressure import direct12
from periodic_velocity_pressure import recover

ROOT=Path('data/direct-flow-validation/mixed-lattice-v2')
REF=Path('data/direct-flow-validation/mixed-reference-v1/mixed-72-40')
OUT=Path('data/direct-flow-validation/mixed-velocity-pressure-v1')
REPORT=Path('docs/evidence/mixed-velocity-pressure.json')
PLAN=Path('docs/mixed-velocity-pressure-diagnostic-plan.md')
FROZEN=Path('docs/evidence/mixed-flow-lattice.json')
LATTICE_AUDIT=Path('docs/evidence/mixed-flow-lattice-audit.json')
REFERENCE_AUDIT=Path('docs/evidence/mixed-flow-reference.json')
SOURCES=[str(PLAN),'scripts/periodic_velocity_pressure.py','scripts/direct_mixed_velocity_pressure.py',
    'scripts/diagnose_mixed_velocity_pressure.py','scripts/audit_mixed_flow_reference.py',
    'scripts/audit_mixed_flow_lattice.py','scripts/test_periodic_velocity_pressure.py',
    'scripts/direct_periodic_velocity_pressure.py','scripts/mixed_flow_spectral_reference.py']


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    start=time.monotonic();OUT.mkdir(parents=True,exist_ok=True)
    env=os.environ.copy();env['OPENBLAS_NUM_THREADS']='1'
    pre=subprocess.run(['python3','scripts/test_periodic_velocity_pressure.py'],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,env=env,check=False)
    (OUT/'formulation-precheck.log').write_bytes(pre.stdout)
    if pre.returncode:raise ValueError('formulation precheck failed')
    frozen=json.loads(FROZEN.read_text());la=json.loads(LATTICE_AUDIT.read_text());ra=json.loads(REFERENCE_AUDIT.read_text())
    refreport=json.loads((REF/'report.json').read_text())
    if (sha(ROOT/'results.json')!=sha(FROZEN) or la['results_sha256']!=sha(FROZEN) or not la['passed'] or not ra['passed']
        or frozen['variant_passed']!={'equilibrium':True,'corrected':False} or not frozen['original_beltrami_failed']
        or sha(ROOT/'contract.json')!=frozen['contract_sha256'] or sha(REF/'report.json')!=ra['report_sha256']['mixed-72-40']):
        raise ValueError('frozen campaign/reference binding or original gate mismatch')
    if (refreport['kind'],refreport['n'],refreport['steps'],refreport['duration_s'])!=('mixed',72,40,.04):raise ValueError('reference metadata')
    for name,h in refreport['output_sha256'].items():
        if sha(REF/name)!=h:raise ValueError('reference input hash mismatch')
    if len(frozen['runs'])!=20:raise ValueError('expected 20 archived runs')
    for row in frozen['runs']:
        path=ROOT/row['variant']/row['name']
        if row['status']!='completed' or row['exit_code']!=0 or row['timed_out'] or not row['resource_passed']:
            raise ValueError('invalid archived run status')
        for filename in ('velocity.f64','density.f64','report.json'):
            if sha(path/filename)!=row['output_sha256'][filename]:raise ValueError('archived run field hash mismatch')
        if json.loads((path/'report.json').read_text())!=row['report']:raise ValueError('archived run metadata mismatch')
    rv=np.fromfile(REF/'velocity.f64',dtype='<f8').reshape(72,72,72,3)
    rp=np.fromfile(REF/'pressure.f64',dtype='<f8').reshape(72,72,72)
    refs={};direct_samples={}
    for n in (12,24,48):
        vr,vi=sample_centers(rv,n);pr,pi=sample_centers(rp,n)
        max_delta=0.
        for index in ((0,0,0),(n//3,n//4,n//2)):
            max_delta=max(max_delta,float(np.max(np.abs(direct_dft(rv,n,index)-vr[index]))),
                          float(abs(direct_dft(rp,n,index)-pr[index])))
        if max_delta>1e-11 or max(vi,pi)>1e-10:raise ValueError('reference interpolation check failed')
        refs[n]=(vr,pr);direct_samples[str(n)]={'max_sample_abs':max_delta,'max_imaginary':max(vi,pi)}
        np.save(OUT/f'reference-{n}-velocity.npy',vr,allow_pickle=False)
        np.save(OUT/f'reference-{n}-pressure.npy',pr,allow_pickle=False)
    direct_checks=[]
    for row in frozen['runs']:
        rep=row['report'];n=rep['dimensions'][0]
        if n!=12:continue
        path=ROOT/row['variant']/row['name'];u=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        vel,p=direct12(u);recovered=recover(u,.004,1060.);vr,pr=refs[n]
        vdiff=float(np.linalg.norm(vel-recovered['velocity'])/np.linalg.norm(vr))
        pdiff=float(np.linalg.norm(p-recovered['pressure'])/np.linalg.norm(pr))
        direct_checks.append({'variant':row['variant'],'backend':row['backend'],'velocity_difference':vdiff,'pressure_difference':pdiff})
    if len(direct_checks)!=4 or any(max(c['velocity_difference'],c['pressure_difference'])>1e-10 for c in direct_checks):
        raise ValueError('direct 12-grid formulation check failed')
    records=[];arrays={};frozen_error_difference=0.
    for row in frozen['runs']:
        rep=row['report'];n=rep['dimensions'][0];steps=rep['steps'];variant=row['variant'];backend=row['backend']
        if rep['dimensions']!=[n,n,n] or n not in refs or abs(steps*rep['timestep_s']-.04)>1e-14 or rep['case']!='mixed':raise ValueError('grid/time mismatch')
        path=ROOT/variant/row['name'];u=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        rho=np.fromfile(path/'density.f64',dtype='<f8').reshape(n,n,n)
        if not np.isfinite(u).all() or not np.isfinite(rho).all() or np.any(rho<=0):raise ValueError('invalid fields')
        vr,pr=refs[n];denp=np.linalg.norm(pr);denv=np.linalg.norm(vr)
        eos=(rep['spacing_m']/rep['timestep_s'])**2/3*(rho-rho.mean())
        calc=recover(u,.004,1060.);p=calc['pressure'];v=calc['velocity']
        eos_error=float(np.linalg.norm(eos-pr)/denp);vel_error=float(np.linalg.norm(u-vr)/denv)
        key=f'{variant}-{n}-{steps}-{backend}'
        old=frozen['metrics'][key]
        frozen_error_difference=max(frozen_error_difference,abs(eos_error-old['pressure_error']),abs(vel_error-old['velocity_error']))
        if calc['pressure_residual']>1e-10 or calc['divergence_normalized']>1e-10:raise ValueError('field formulation gate')
        np.save(OUT/(key+'-pressure.npy'),p,allow_pickle=False);np.save(OUT/(key+'-velocity.npy'),v,allow_pickle=False)
        arrays[key]={'eos':eos,'pressure':p,'reference':pr}
        records.append({'key':key,'n':n,'steps':steps,'variant':variant,'backend':backend,
            'velocity_error_before_projection':vel_error,'velocity_error_after_projection':float(np.linalg.norm(v-vr)/denv),
            'velocity_projection_filter_change':calc['relative_velocity_change'],'eos_pressure_error':eos_error,
            'poisson_pressure_error':float(np.linalg.norm(p-pr)/denp),'poisson_vs_eos_difference_over_reference':float(np.linalg.norm(p-eos)/denp),
            'poisson_residual':calc['pressure_residual'],'projected_divergence_normalized':calc['divergence_normalized'],
            'pressure_sha256':sha(OUT/(key+'-pressure.npy')),'velocity_sha256':sha(OUT/(key+'-velocity.npy')),
            'input_velocity_sha256':sha(path/'velocity.f64'),'input_density_sha256':sha(path/'density.f64')})
    comparisons={}
    for variant in ('equilibrium','corrected'):
        for backend in ('cpu','vulkan'):
            names=[f'{variant}-24-{steps}-{backend}' for steps in (164,328,656)]
            den=np.linalg.norm(arrays[names[0]]['reference'])
            comparisons[f'{variant}-{backend}-time']={field:[float(np.linalg.norm(arrays[a][field]-arrays[b][field])/den)
                for a,b in zip(names,names[1:])] for field in ('eos','pressure')}
        for n,steps in ((12,41),(24,164),(48,653),(24,328),(24,656)):
            a=arrays[f'{variant}-{n}-{steps}-cpu'];b=arrays[f'{variant}-{n}-{steps}-vulkan'];den=np.linalg.norm(a['reference'])
            comparisons[f'{variant}-{n}-{steps}-cpu-vulkan']={field:float(np.linalg.norm(a[field]-b[field])/den) for field in ('eos','pressure')}
    checks={'formulation_precheck':pre.returncode==0,'reference_samples':all(r['max_sample_abs']<=1e-11 for r in direct_samples.values()),
        'direct_12_grid':len(direct_checks)==4,'frozen_eos_and_velocity':frozen_error_difference<=1e-10,
        'run_count':len(records)==20,'finite':all(math.isfinite(v) for row in records for v in row.values() if isinstance(v,float)),
        'poisson_residuals':all(r['poisson_residual']<=1e-10 for r in records),
        'projected_divergence':all(r['projected_divergence_normalized']<=1e-10 for r in records)}
    report={'schema':'hemo-mixed-velocity-pressure-v1','passed':all(checks.values()),'formulation_checks':checks,
        'frozen_error_maximum_difference':frozen_error_difference,'reference_direct_samples':direct_samples,'direct_12_checks':direct_checks,
        'runs':records,'comparisons':comparisons,'selected_source_sha256':{p:sha(p) for p in SOURCES},
        'frozen_campaign_sha256':sha(FROZEN),'frozen_lattice_audit_sha256':sha(LATTICE_AUDIT),'frozen_reference_audit_sha256':sha(REFERENCE_AUDIT),
        'reference_report_sha256':sha(REF/'report.json'),'reference_input_sha256':refreport['output_sha256'],
        'reference_sample_sha256':{str(n):{'pressure':sha(OUT/f'reference-{n}-pressure.npy'),'velocity':sha(OUT/f'reference-{n}-velocity.npy')} for n in (12,24,48)},
        'wall_s':time.monotonic()-start,'max_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'python':sys.version,'numpy':np.__version__,'platform':platform.platform(),
        'scope':'post-processing of observed synthetic periodic mixed flow; not an accepted solver or clinical holdout',
        'original_mixed_corrected_gate_failed':True,'original_beltrami_gate_failed':True,'clinical_acceptance':False}
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':report['passed'],'checks':checks,'direct':direct_checks,
        'runs':[{k:r[k] for k in ('key','eos_pressure_error','poisson_pressure_error','velocity_projection_filter_change')} for r in records],
        'comparisons':comparisons,'wall_s':report['wall_s'],'rss_kib':report['max_rss_kib']},indent=2))
    return 0 if report['passed'] else 1


if __name__=='__main__':raise SystemExit(main())
