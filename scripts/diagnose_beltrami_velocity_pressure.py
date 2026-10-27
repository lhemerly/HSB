#!/usr/bin/env python3
"""Post-process archived periodic Beltrami fields with pressure Poisson solve."""
import hashlib
import json
import math
from pathlib import Path
import platform
import resource
import sys
import time

import numpy as np
from audit_beltrami_flow import exact
from direct_periodic_velocity_pressure import direct
from periodic_velocity_pressure import recover

ROOT=Path('data/direct-flow-validation/beltrami-v3')
OUT=Path('data/direct-flow-validation/beltrami-velocity-pressure-v1')
REPORT=Path('docs/evidence/beltrami-velocity-pressure.json')
PLAN=Path('docs/beltrami-velocity-pressure-diagnostic-plan.md')
REFERENCE=Path('docs/evidence/direct-flow-beltrami-results.json')
PREVIOUS_AUDIT=Path('docs/evidence/direct-flow-beltrami-audit.json')
SOURCES=['scripts/periodic_velocity_pressure.py','scripts/direct_periodic_velocity_pressure.py',
         'scripts/diagnose_beltrami_velocity_pressure.py','scripts/audit_beltrami_flow.py',
         'scripts/audit_direct_flow_benchmark.py',str(PLAN)]


def sha(path):
    with Path(path).open('rb') as stream:return hashlib.file_digest(stream,'sha256').hexdigest()


def rel(a,b):
    denom=np.linalg.norm(np.asarray(b).ravel()); num=np.linalg.norm((np.asarray(a)-np.asarray(b)).ravel())
    return float(num/denom) if denom else float(num)


def main():
    start=time.monotonic();OUT.mkdir(parents=True,exist_ok=True)
    result=json.loads(REFERENCE.read_text());previous=json.loads(PREVIOUS_AUDIT.read_text())
    if (sha(ROOT/'results.json')!=sha(REFERENCE) or previous['results_sha256']!=sha(REFERENCE)
        or not previous['audit_passed'] or previous['benchmark_passed'] or result['passed_all_declared_gates']
        or sha(ROOT/'contract.json')!=result['contract_sha256']
        or sha(ROOT/'sources/docs/direct-flow-beltrami-plan.md')!=result['plan_sha256']):
        raise ValueError('frozen benchmark provenance or failed gate mismatch')
    nominal={8:23,16:91,32:363}
    checks={};analytic=[]
    for n in (8,16,32):
        u,p,_=exact(n,.05);out=recover(u,.004,1060.)
        row={'n':n,'velocity_error':rel(out['velocity'],u),'pressure_error':rel(out['pressure'],p),
             'poisson_residual':out['pressure_residual'],'divergence_normalized':out['divergence_normalized']}
        analytic.append(row)
    checks['analytic']=all(max(r['velocity_error'],r['pressure_error'],r['poisson_residual'],r['divergence_normalized'])<=1e-10 for r in analytic)
    u,p,_=exact(8,.05);fft=recover(u,.004,1060.);direct_u,direct_p=direct(u,.004,1060.)
    direct_exact={'velocity_error':rel(direct_u,fft['velocity']),'pressure_error':rel(direct_p,fft['pressure'])}
    checks['direct_analytic']=max(direct_exact.values())<=1e-10
    if not all(checks.values()): raise ValueError('analytical or direct precheck failed')
    selected=[row for row in result['runs'] if row['name'].startswith('beltrami-')]
    if len(selected)!=10: raise ValueError('unexpected archived run count')
    for row in selected:
        path=ROOT/row['name']
        for filename in ('velocity.f64','density.f64','report.json'):
            if sha(path/filename)!=row['output_sha256'][filename]: raise ValueError('archive file hash mismatch')
        if json.loads((path/'report.json').read_text())!=row['report'] or row['exit_code']!=0 or row['timed_out']:
            raise ValueError('archived run metadata mismatch')
    observed_u=np.fromfile(ROOT/'beltrami-8-23-cpu/velocity.f64',dtype='<f8').reshape(8,8,8,3)
    fft=recover(observed_u,.004,1060.);du,dp=direct(observed_u,.004,1060.)
    direct_observed={'velocity_error':rel(du,fft['velocity']),'pressure_error':rel(dp,fft['pressure'])}
    checks['direct_archived_8_cpu']=max(direct_observed.values())<=1e-10
    if not checks['direct_archived_8_cpu']: raise ValueError('archived direct DFT precheck failed')
    records=[];arrays={}
    for row in selected:
        name=row['name'];path=ROOT/name;rep=row['report'];n=rep['dimensions'][0]
        if rep['dimensions']!=[n,n,n] or rep['physical_time_s']!=.05 or rep['case']!='beltrami':
            raise ValueError('unexpected physical grid')
        u=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        rho=np.fromfile(path/'density.f64',dtype='<f8').reshape(n,n,n)
        if not np.isfinite(u).all() or not np.isfinite(rho).all() or np.any(rho<=0): raise ValueError('invalid input field')
        ref_u,ref_p,_=exact(n,.05)
        eos=(rep['spacing_m']/rep['timestep_s'])**2/3*(rho-rho.mean())
        out=recover(u,.004,1060.);recovered=out['pressure']
        eos_error=rel(eos,ref_p)
        if abs(eos_error-result['metrics'][name]['relative_pressure_l2'])>1e-10:
            raise ValueError('frozen equation-of-state error mismatch')
        if out['pressure_residual']>1e-10 or out['divergence_normalized']>1e-10:
            raise ValueError('post-processed field residual gate failed')
        np.save(OUT/(name+'-pressure.npy'),recovered,allow_pickle=False)
        np.save(OUT/(name+'-velocity.npy'),out['velocity'],allow_pickle=False)
        arrays[name]={'eos':eos,'pressure':recovered,'velocity':out['velocity'],'reference':ref_p}
        records.append({'name':name,'n':n,'steps':rep['steps'],'backend':rep['backend']['kind'],
            'velocity_error_before_projection':rel(u,ref_u),'velocity_error_after_projection':rel(out['velocity'],ref_u),
            'velocity_projection_filter_change':out['relative_velocity_change'],
            'eos_pressure_error':eos_error,'poisson_pressure_error':rel(recovered,ref_p),
            'poisson_vs_eos_difference_over_reference':float(np.linalg.norm((recovered-eos).ravel())/np.linalg.norm(ref_p.ravel())),
            'poisson_residual':out['pressure_residual'],'projected_divergence_normalized':out['divergence_normalized'],
            'max_imaginary':out['max_imaginary'],'pressure_sha256':sha(OUT/(name+'-pressure.npy')),
            'velocity_sha256':sha(OUT/(name+'-velocity.npy')),
            'input_velocity_sha256':sha(path/'velocity.f64'),'input_density_sha256':sha(path/'density.f64')})
    comparisons={}
    for n,steps in nominal.items():
        a=arrays[f'beltrami-{n}-{steps}-cpu'];b=arrays[f'beltrami-{n}-{steps}-vulkan'];den=np.linalg.norm(a['reference'].ravel())
        comparisons[f'{n}-cpu-vulkan']={key:float(np.linalg.norm((a[key]-b[key]).ravel())/den) for key in ('eos','pressure')}
    for backend in ('cpu','vulkan'):
        names=[f'beltrami-16-{steps}-{backend}' for steps in (91,182,364)]
        den=np.linalg.norm(arrays[names[0]]['reference'].ravel())
        comparisons[f'{backend}-time_sensitivity']={key:[float(np.linalg.norm((arrays[a][key]-arrays[b][key]).ravel())/den)
            for a,b in zip(names,names[1:])] for key in ('eos','pressure')}
    checks.update({'all_runs':len(records)==10,'poisson_residuals':all(r['poisson_residual']<=1e-10 for r in records),
        'projected_divergence':all(r['projected_divergence_normalized']<=1e-10 for r in records),
        'finite_results':all(math.isfinite(v) for row in records for v in row.values() if isinstance(v,float))})
    report={'schema':'hemo-beltrami-velocity-pressure-v1','formulation_checks':checks,'passed':all(checks.values()),
        'analytic':analytic,'direct_analytic':direct_exact,'direct_archived_8_cpu':direct_observed,'runs':records,'comparisons':comparisons,
        'source_sha256':{p:sha(p) for p in SOURCES},'frozen_benchmark_sha256':sha(REFERENCE),'frozen_audit_sha256':sha(PREVIOUS_AUDIT),
        'wall_s':time.monotonic()-start,'max_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'python':sys.version,'numpy':np.__version__,'platform':platform.platform(),
        'scope':'post-processing of observed synthetic periodic fields; not a solver correction or pressure-boundary solution',
        'original_benchmark_still_failed':True,'clinical_acceptance':False}
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':report['passed'],'checks':checks,'runs':[{k:r[k] for k in ('name','eos_pressure_error','poisson_pressure_error','velocity_projection_filter_change')} for r in records],
        'comparisons':comparisons,'wall_s':report['wall_s']},indent=2))
    return 0 if report['passed'] else 1


if __name__=='__main__':raise SystemExit(main())
