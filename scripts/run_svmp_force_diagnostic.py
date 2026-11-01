#!/usr/bin/env python3
"""Run the separately identified observation-only native build on pinned slabs."""
import argparse
import csv
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

from compare_svmultiphysics_electromechanics import compare
from fetch_electromechanics_case import verify,retain_case,MANIFEST
from verify_upstream_build_source import verify as verify_source


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('diagnostic_build',type=Path);p.add_argument('runtime_baseline',type=Path)
    p.add_argument('case_input',type=Path);p.add_argument('new_output',type=Path)
    p.add_argument('--model',choices=['Regazzoni','NashPanfilov','LandNiederer'],default='Regazzoni')
    p.add_argument('--iterations',type=int,default=6);p.add_argument('--linear-absolute',type=float)
    p.add_argument('--disabled',action='store_true');a=p.parse_args()
    assert 6<=a.iterations<=30
    if a.linear_absolute is not None:assert 1e-20<=a.linear_absolute<=1e-12
    build=a.diagnostic_build.resolve();profile=build/'diagnostic-source-manifest.json'
    record=json.loads((build/'build.json').read_bytes());assert record['schema']=='heart-svmp-force-diagnostic-build-v1' and record['status']=='completed'
    assert verify_source(profile,build/'source')==record['diagnostic_source']==record['diagnostic_source_after_build']
    solver=build/record['binary_relative_path'];assert sha(solver)==record['solver_sha256']
    inputs=a.case_input.resolve();verified=verify(inputs)
    previous=json.loads((a.runtime_baseline/'execution.json').read_bytes())
    env={k:os.environ[k] for k in ['HOME','USER'] if k in os.environ}
    env.update(PATH='/usr/bin:/bin',LC_ALL='C',OMP_NUM_THREADS='1',OPENBLAS_NUM_THREADS='1',
        OPAL_PREFIX=previous['runtime_prefix_asserted'],PMIX_PREFIX=previous['runtime_prefix_asserted'],PRTE_PREFIX=previous['runtime_prefix_asserted'],
        LD_LIBRARY_PATH=':'.join(previous['library_directories_asserted']))
    if not a.disabled:env['HEART_FORCE_DIAGNOSTICS']='1'
    os.umask(0o077);out=a.new_output.resolve();out.mkdir();retain_case(inputs,out/'original-case');retain_case(inputs,out/'case')
    shutil.copyfile(build/'build.json',out/'diagnostic-build-record.json')
    cfg=out/'case/electromechanics/slab'/('solver_'+a.model+'.xml')
    original=cfg.read_text();effective=original
    if a.iterations!=6:effective=effective.replace('<Max_iterations> 6 </Max_iterations>',f'<Max_iterations> {a.iterations} </Max_iterations>')
    if a.linear_absolute is not None:
        old='<Absolute_tolerance> 1e-14 </Absolute_tolerance>';assert effective.count(old)==1
        effective=effective.replace(old,f'<Absolute_tolerance> {a.linear_absolute} </Absolute_tolerance>')
    cfg.write_text(effective)
    receipt={'schema':'heart-svmp-force-diagnostic-run-v1','status':'running','model':a.model,'iterations':a.iterations,
        'linear_absolute':a.linear_absolute,'observations_enabled':not a.disabled,'solver_sha256':sha(solver),
        'diagnostic_build_record_sha256':sha(out/'diagnostic-build-record.json'),'case_manifest_sha256':verified['case_manifest_sha256'],
        'effective_xml_sha256':sha(cfg),'limits':{'cpu_s':90,'wall_s':120,'address_space_bytes':8589934592,'file_bytes':134217728},
        'units':'fixed slab: length mm, time ms, mass g, unscaled assembled force N; corrections are acceleration mm/ms^2 and displacement mm',
        'scope':'diagnostic derivative only; neither pristine-build identity nor mechanical convergence is implied by process completion'}
    (out/'execution.json').write_text(json.dumps(receipt,indent=2)+'\n');start=time.monotonic()
    try:
        with (out/'solver.log').open('x') as log:
            r=subprocess.run(['prlimit','--cpu=90','--as=8589934592','--fsize=134217728','--nofile=256','--core=0','--',str(solver),cfg.name],cwd=cfg.parent,env=env,stdout=log,stderr=subprocess.STDOUT,timeout=120)
        receipt.update(exit_code=r.returncode,elapsed_s=time.monotonic()-start,solver_log_sha256=sha(out/'solver.log'))
        assert r.returncode==0 and sha(cfg)==receipt['effective_xml_sha256']
        verify(out/'original-case')
        for name,item in json.loads(MANIFEST.read_bytes())['files'].items():
            actual=out/'case'/name
            if actual==cfg:continue
            assert actual.stat().st_size==item['size'] and sha(actual)==item['sha256']
        assert verify_source(profile,build/'source')==record['diagnostic_source'] and sha(solver)==record['solver_sha256']
        native=cfg.parent/'1-procs/result_001.vtu'
        receipt['result']={'file':str(native.relative_to(out)),'sha256':sha(native),'bytes':native.stat().st_size}
        comparison=compare(a.model,(inputs/f'electromechanics/slab/result_{a.model}_001.vtu').read_bytes(),native.read_bytes(),(out/'solver.log').read_bytes(),maximum_iterations=a.iterations)
        (out/'comparison.json').write_text(json.dumps(comparison,indent=2,sort_keys=True)+'\n')
        if not a.disabled:
            arrays={}
            for name in ['heart-force-residual.csv','heart-corrections.csv']:
                source=cfg.parent/name
                with source.open() as f:rows=list(csv.DictReader(f))
                # A successful residual test may stop before the cap.
                assert len(rows)==comparison['structural_log']['steps'][0]['iteration']
                arrays[name]={'sha256':sha(source),'rows':rows}
            (out/'diagnostics.json').write_text(json.dumps(arrays,indent=2,sort_keys=True)+'\n')
        receipt['status']='completed_unvalidated'
    except (AssertionError,OSError,ValueError,subprocess.TimeoutExpired) as exc:
        receipt.update(status='failed',error=str(exc),elapsed_s=time.monotonic()-start)
    (out/'execution.json').write_text(json.dumps(receipt,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps({'status':receipt['status'],'model':a.model,'observations_enabled':not a.disabled}))
    if receipt['status']=='failed':raise SystemExit(1)


if __name__=='__main__':main()
