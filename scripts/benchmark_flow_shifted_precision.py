#!/usr/bin/env python3
"""Predeclared centered-f32 CPU comparison against frozen f64 reference."""
import argparse,json,os,signal,subprocess,time
from pathlib import Path
import shutil
import numpy as np
import benchmark_direct_flow as common
import benchmark_flow_f64_evolution as ref

PLAN=Path('docs/direct-flow-shifted-population-plan.md')
REFERENCE=Path('data/direct-flow-validation/f64-evolution-v1')
OLD=Path('data/direct-flow-validation/beltrami-v1')
HELD=Path('data/direct-flow-validation/continuity-holdout-v1')


def run(out,exe,name,initial,n,total,steps,t,start):
    target=out/name;cmd=[str(exe),str(initial),str(n),str(total),str(steps),str(t),str(target)]
    stdout=out/(name+'.stdout');stderr=out/(name+'.stderr');begin=time.monotonic();timeout=False
    with stdout.open('x') as o,stderr.open('x') as e:
        p=subprocess.Popen(cmd,stdout=o,stderr=e,start_new_session=True)
        while True:
            pid,status,usage=os.wait4(p.pid,os.WNOHANG)
            if pid:code=os.waitstatus_to_exitcode(status);p.returncode=code;break
            if time.monotonic()-begin>120 or time.monotonic()-start>1800:
                timeout=True
                try:os.killpg(p.pid,signal.SIGKILL)
                except ProcessLookupError:pass
            time.sleep(.01)
    report=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
    files={f.name:common.sha(f) for f in sorted(target.iterdir()) if f.is_file()} if target.exists() else {}
    row={'name':name,'command':cmd,'initial_sha256':common.sha(initial),'exit_code':code,'timed_out':timeout,
       'wall_s':time.monotonic()-begin,'maximum_rss_kib':usage.ru_maxrss,'stdout_sha256':common.sha(stdout),
       'stderr_sha256':common.sha(stderr),'output_sha256':files,'report':report,
       'runtime_passed':code==0 and not timeout and usage.ru_maxrss<=2*1024*1024 and report is not None}
    common.save(out/(name+'.run.json'),row);print(json.dumps({'name':name,'status':code,'wall_s':row['wall_s']}),flush=True);return row


def main(out,binary):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[PLAN,script,Path('scripts/benchmark_direct_flow.py'),Path('scripts/benchmark_flow_f64_evolution.py'),Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    exe=out/'shifted_precision';shutil.copy2(binary,exe)
    baseline=json.loads((REFERENCE/'results.json').read_text());assert baseline['completed']
    assert common.sha(REFERENCE/'contract.json')==baseline['contract_sha256']
    byname={r['name']:r for r in baseline['runs']}
    for row in baseline['runs']:
        for filename,digest in row['output_sha256'].items():assert common.sha(REFERENCE/row['name']/filename)==digest
    cases=[]
    for s in [91,182,364]:cases.append(('original','beltrami',16,s,.05,.005,OLD))
    for case in ('holdout-control','holdout-continuity'):
        for s in (164,328,656):cases.append(('holdout',case,24,s,.04,.006,HELD))
    common.save(out/'contract.json',{'schema':'hemo-shifted-precision-contract-v1','plan_sha256':common.sha(PLAN),
      'source_sha256':hashes,'binary_sha256':common.sha(exe),'reference_results_sha256':common.sha(REFERENCE/'results.json'),
      'cases':[[c,k,n,s,t] for c,k,n,s,t,_,_ in cases],
      'one_step_max_absolute_population_difference':2e-7,'pressure_relative_to_f64_reference_max':.01,
      'velocity_relative_to_f64_reference_max':.005,'build_command':'cargo +1.99.0 build --release -p hemo-solver-3d --example shifted_precision --locked --offline'})
    initial=OLD/'beltrami-16-91-cpu/initial.f32';one=run(out,exe,'one-step',initial,16,91,1,.05,start)
    if not one['runtime_passed']:raise RuntimeError('one-step process failed')
    shifted=np.fromfile(out/'one-step/trial.f64',dtype='<f8');precise=np.fromfile(REFERENCE/'one-step-rounded/trial.f64',dtype='<f8')
    error=float(np.max(np.abs(shifted-precise)));common.save(out/'one-step-verification.json',{'passed':error<=2e-7,'max_absolute_population_difference':error,'run':one})
    if error>2e-7:raise RuntimeError('one-step verification failed')
    runs=[];metrics={};all_gates={}
    for campaign,case,n,s,t,amp,root in cases:
        if time.monotonic()-start>1800 or common.disk_bytes(out)>1024**3:break
        name=f'{campaign}-{case}-{n}-{s}';initial=root/f'{case}-{n}-{s}-cpu/initial.f32';f64name=name+'-rounded'
        assert common.sha(initial)==byname[f64name]['initial_sha256']
        row=run(out,exe,name,initial,n,s,s,t,start);runs.append(row)
        if not row['runtime_passed']:all_gates[name]=False;continue
        v=np.fromfile(out/name/'velocity.f64',dtype='<f8').reshape(n,n,n,3);rho=np.fromfile(out/name/'density.f64',dtype='<f8').reshape(n,n,n)
        rv=np.fromfile(REFERENCE/f64name/'velocity.f64',dtype='<f8').reshape(n,n,n,3);rrho=np.fromfile(REFERENCE/f64name/'density.f64',dtype='<f8').reshape(n,n,n)
        factor=(ref.H/n/(t/s))**2/3;p=factor*(rho-rho.mean());rp=factor*(rrho-rrho.mean());exact_v,exact_p=ref.reference(n,amp,t)
        pn=np.linalg.norm(exact_p);vn=np.linalg.norm(exact_v)
        metric={'pressure_difference_to_f64_relative_reference':float(np.linalg.norm(p-rp)/pn),
          'velocity_difference_to_f64_relative_reference':float(np.linalg.norm(v-rv)/vn),
          'pressure_relative_l2':float(np.linalg.norm(p-exact_p)/pn),
          'velocity_relative_l2':float(np.linalg.norm(v-exact_v)/vn),
          'maximum_mach':row['report']['maximum_mach'],'relative_mass_drift':row['report']['relative_mass_drift'],
          'positive_density':bool(np.all(rho>0)),'finite_fields':bool(np.isfinite(v).all() and np.isfinite(rho).all())}
        metrics[name]=metric;all_gates[name]=metric['pressure_difference_to_f64_relative_reference']<=.01 and metric['velocity_difference_to_f64_relative_reference']<=.005 and metric['maximum_mach']<=.15 and metric['relative_mass_drift']<=.002 and metric['positive_density'] and metric['finite_fields']
    complete=len(runs)==9 and all(r['runtime_passed'] for r in runs) and len(metrics)==9
    limits=time.monotonic()-start<=1800 and common.disk_bytes(out)<=1024**3
    result={'schema':'hemo-shifted-precision-diagnostic-v1','completed':complete,'passed_all_declared_gates':complete and limits and all(all_gates.values()),
      'failed_gates':[k for k,v in all_gates.items() if not v], 'one_step_verification_sha256':common.sha(out/'one-step-verification.json'),
      'contract_sha256':common.sha(out/'contract.json'),'source_sha256':hashes,'binary_sha256':common.sha(exe),
      'runs':runs,'metrics':metrics,'gates':all_gates,'elapsed_s':time.monotonic()-start,'original_benchmark_passed':False,'clinical_acceptance':False,'general_3d_acceptance':False}
    common.save(out/'results.json',result);print(json.dumps({'completed':complete,'passed':result['passed_all_declared_gates'],'failed_gates':result['failed_gates']}),flush=True)
    return result['passed_all_declared_gates']

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',type=Path,required=True);p.add_argument('--binary',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if main(a.output,a.binary) else 2)
