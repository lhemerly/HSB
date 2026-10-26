#!/usr/bin/env python3
"""Verify an actual CPU-only build, explicit GPU rejection and frozen-case parity."""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import time


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def validate(binary,build,out):
    out.mkdir(parents=True,exist_ok=False);started=time.monotonic()
    record=json.loads(build.read_text());assert record['passed'] and sha(binary)==record['cpu_binary_sha256']
    assert all(sha(build.parent/'sources'/p)==h for p,h in record['source_sha256'].items())
    executable=out/'direct_flow_benchmark-cpu';shutil.copy2(binary,executable)
    tree=out/'cargo-tree.txt'
    with tree.open('x') as o:
        result=subprocess.run(['cargo','+1.99.0','tree','--locked','--offline','-p','hemo-solver-3d',
                               '--no-default-features','-e','normal'],stdout=o,stderr=subprocess.PIPE,text=True)
    assert result.returncode==0 and 'wgpu v' not in tree.read_text() and 'burn-' not in tree.read_text()
    cases=[('channel',32,1450,'cpu','data/direct-flow-validation/campaign-v2/channel-32-1450-cpu'),
           ('beltrami',32,363,'cpu','data/direct-flow-validation/beltrami-v1/beltrami-32-363-cpu'),
           ('channel',8,91,'vulkan',None)]
    rows=[]
    for case,n,steps,backend,prior in cases:
        name=case+'-'+backend;target=out/name;stdout=out/(name+'.stdout');stderr=out/(name+'.stderr')
        cmd=[str(executable),case,str(n),str(steps),backend,str(target)];begin=time.monotonic()
        with stdout.open('x') as o,stderr.open('x') as e:r=subprocess.run(cmd,stdout=o,stderr=e,timeout=120)
        row={'case':case,'backend':backend,'command':cmd,'exit_code':r.returncode,
             'wall_seconds':time.monotonic()-begin,'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr)}
        if backend=='vulkan':
            assert r.returncode!=0 and not (target/'report.json').exists()
            failure=json.loads((target/'failure.json').read_text())
            assert failure['status']=='failed' and 'not enabled' in failure['error']
            assert not (target/'trial.f32').exists() and not (target/'velocity.f64').exists()
            row['explicit_failure']=failure
        else:
            assert r.returncode==0
            report=json.loads((target/'report.json').read_text());assert report['backend']['kind']=='CPU'
            prior=Path(prior);original=json.loads((prior/'report.json').read_text())
            assert report['dimensions']==original['dimensions'] and report['steps']==original['steps']
            row['bytewise_equal']={f:sha(target/f)==sha(prior/f) for f in ['initial.f32','trial.f32','velocity.f64','density.f64']}
        rows.append(row)
    result={'schema':'hemo-direct-flow-cpu-only-checks-v1','passed':True,
            'all_original_numerical_files_bitwise_equal':all(all(r['bytewise_equal'].values()) for r in rows if 'bytewise_equal' in r),
            'gpu_request_explicitly_rejected':True,'no_gpu_or_burn_runtime_dependencies':True,
            'build_sha256':sha(build),'binary_sha256':sha(executable),'script_sha256':sha(__file__),
            'cargo_tree_sha256':sha(tree),'cases':rows,'wall_seconds':time.monotonic()-started,
            'clinical_acceptance':False,'upload_or_publication':False}
    with (out/'checks.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps({'passed':True,'identical':result['all_original_numerical_files_bitwise_equal'],
                      'gpu_request_rejected':True,'wall_seconds':result['wall_seconds']}))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--build',type=Path,required=True)
    p.add_argument('--output',type=Path,required=True);args=p.parse_args();validate(args.binary,args.build,args.output)
