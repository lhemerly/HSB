#!/usr/bin/env python3
"""Reproduce the native three-model slab; completion is not convergence."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

from compare_svmultiphysics_electromechanics import compare, structural_log
from compare_svmultiphysics_upstream_run import native_build_context
from fetch_electromechanics_case import MANIFEST,ROOT,verify,retain_case


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('solver',type=Path);p.add_argument('runtime_baseline',type=Path)
    p.add_argument('inputs',type=Path);p.add_argument('new_output',type=Path)
    p.add_argument('--with-transient',action='store_true');args=p.parse_args()
    solver=args.solver.resolve();base=args.runtime_baseline.resolve();inputs=args.inputs.resolve()
    checked=verify(inputs);previous=json.loads((base/'execution.json').read_bytes())
    assert previous['status']=='completed_unvalidated' and sha(solver)==previous['solver_sha256']
    build=json.loads((base/'build-record.json').read_bytes());source=json.loads((ROOT/'docs/evidence/svmultiphysics-build-source-manifest.json').read_bytes())
    assert build['status']=='completed' and build['solver_sha256']==sha(solver) and build['source_after_build']==build['source']
    assert build['source']['revision']==source['revision'] and build['source']['manifest_sha256']==sha(ROOT/'docs/evidence/svmultiphysics-build-source-manifest.json')
    env={k:os.environ[k] for k in ['HOME','USER'] if k in os.environ}
    env.update(PATH='/usr/bin:/bin',LC_ALL='C',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
        OPAL_PREFIX=previous['runtime_prefix_asserted'],PMIX_PREFIX=previous['runtime_prefix_asserted'],PRTE_PREFIX=previous['runtime_prefix_asserted'],
        LD_LIBRARY_PATH=':'.join(previous['library_directories_asserted']))
    os.umask(0o077);out=args.new_output.resolve();out.mkdir()
    cases=[(m,1) for m in ('Regazzoni','NashPanfilov','LandNiederer')]
    if args.with_transient:cases.append(('Regazzoni',20))
    results=[]
    for model,steps in cases:
        run=out/(model if steps==1 else model+'-20ms');run.mkdir()
        retain_case(inputs,run/'original-case');retain_case(inputs,run/'case')
        shutil.copyfile(base/'build-record.json',run/'build-record.json')
        config=run/'case/electromechanics/slab'/('solver_'+model+'.xml')
        if steps!=1:
            original=config.read_bytes();tag=b'<Number_of_time_steps> 1 </Number_of_time_steps>'
            assert original.count(tag)==1;config.write_bytes(original.replace(tag,f'<Number_of_time_steps> {steps} </Number_of_time_steps>'.encode()))
        record={'schema':'heart-native-electromechanics-run-v1','status':'running','model':model,'steps':steps,
            'case_revision':checked['revision'],'case_manifest_sha256':checked['case_manifest_sha256'],
            'solver_sha256':sha(solver),'source_build':{'solver_sha256':sha(solver),'record_sha256':sha(base/'build-record.json'),
                'source_revision':source['revision'],'source_manifest_sha256':sha(ROOT/'docs/evidence/svmultiphysics-build-source-manifest.json')},
            'effective_xml_sha256':sha(config),'source_build_record_sha256':sha(run/'build-record.json'),
            'limits':{'cpu_s':90,'wall_s':120,'address_space_bytes':8589934592,'file_bytes':134217728},
            'scope':'native regression/diagnostic only; no production Heart electromechanics adapter or accepted mechanical convergence'}
        (run/'execution.json').write_text(json.dumps(record,indent=2)+'\n')
        start=time.monotonic()
        try:
            with (run/'solver.log').open('x') as log:
                process=subprocess.run(['prlimit','--cpu=90','--as=8589934592','--fsize=134217728','--nofile=256','--core=0','--',str(solver),config.name],cwd=config.parent,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=120)
            record.update(exit_code=process.returncode,elapsed_s=time.monotonic()-start,solver_log_sha256=sha(run/'solver.log'))
            assert process.returncode==0
            verify(run/'original-case')
            verify_manifest=json.loads(MANIFEST.read_bytes())
            for name,item in verify_manifest['files'].items():
                f=run/'case'/name
                if steps!=1 and f==config:continue
                assert f.stat().st_size==item['size'] and sha(f)==item['sha256']
            assert sha(config)==record['effective_xml_sha256'] and sha(solver)==record['solver_sha256']
            relative=f'case/electromechanics/slab/1-procs/result_{steps:03}.vtu'
            record['result']={'file':relative,'sha256':sha(run/relative),'bytes':(run/relative).stat().st_size}
            record['status']='completed_unvalidated'
        except (AssertionError,OSError,subprocess.TimeoutExpired) as exc:
            record.update(status='failed',error=str(exc),elapsed_s=time.monotonic()-start)
        (run/'execution.json').write_text(json.dumps(record,indent=2)+'\n')
        if record['status']=='completed_unvalidated':
            context=native_build_context(run/'execution.json',(run/record['result']['file']).read_bytes(),case_manifest_filename=MANIFEST.name,
                run_schema=record['schema'],input_directory='original-case',reference_name=None)
            if steps==1:
                checked_result=compare(model,(inputs/f'electromechanics/slab/result_{model}_001.vtu').read_bytes(),(run/record['result']['file']).read_bytes(),(run/'solver.log').read_bytes())
            else:
                checked_result={'schema':'heart-native-electromechanics-transient-log-v1','structural_log':structural_log((run/'solver.log').read_bytes(),steps)}
            checked_result['native_source_build']=context
            (run/'comparison.json').write_text(json.dumps(checked_result,indent=2,sort_keys=True,allow_nan=False)+'\n')
        results.append({'case':run.name,'status':record['status']})
        print(json.dumps(results[-1]),flush=True)
    (out/'summary.json').write_text(json.dumps(results,indent=2)+'\n')


if __name__=='__main__':main()
