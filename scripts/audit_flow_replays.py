#!/usr/bin/env python3
"""Compare every frozen numerical artifact across a declared benchmark replay."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def audit(before,after,output):
    old=json.loads((before/'results.json').read_text());new=json.loads((after/'results.json').read_text())
    assert old['schema']==new['schema'] and old['plan_sha256']==new['plan_sha256']
    contract=json.loads((after/'contract.json').read_text());binding=contract['binary_source_binding']
    assert sha(binding['contract_path'])==binding['contract_sha256']
    assert binding['binary_sha256']==new['binary_sha256']==sha(after/'direct_flow_benchmark')
    for p,h in binding['source_sha256'].items():assert sha(Path(binding['source_snapshot_root'])/p)==h
    prior={r['name']:r for r in old['runs']};current={r['name']:r for r in new['runs']}
    assert prior.keys()==current.keys() and len(prior)==len(old['runs'])==len(new['runs'])
    items=[];different=[]
    for name in sorted(prior):
        a,b=prior[name],current[name];assert a['status']==b['status']=='completed'
        for file in ['initial.f32','trial.f32','velocity.f64','density.f64']:
            old_hash=sha(before/name/file);new_hash=sha(after/name/file)
            assert old_hash==a['output_sha256'][file] and new_hash==b['output_sha256'][file]
            equal=old_hash==new_hash;record={'case':name,'file':file,'bytewise_equal':equal}
            if not equal:
                dtype='<f4' if file.endswith('.f32') else '<f8'
                x=np.fromfile(before/name/file,dtype=dtype).astype(float)
                y=np.fromfile(after/name/file,dtype=dtype).astype(float)
                assert x.shape==y.shape and np.isfinite(x).all() and np.isfinite(y).all()
                record['maximum_absolute_difference']=float(np.max(np.abs(x-y)))
                different.append(record)
            items.append(record)
    gate_same=old['gates']==new['gates'] and old['failed_gates']==new['failed_gates']
    result={'schema':'hemo-direct-flow-replay-audit-v1','verified':True,
            'before_results_sha256':sha(before/'results.json'),'after_results_sha256':sha(after/'results.json'),
            'script_sha256':sha(__file__),'cases':len(prior),'numerical_files_compared':len(items),
            'all_numerical_files_bitwise_equal':not different,'different_files':different,
            'gates_identical':gate_same,'before_benchmark_passed':old['passed_all_declared_gates'],
            'after_benchmark_passed':new['passed_all_declared_gates'],'before_failed_gates':old['failed_gates'],
            'after_failed_gates':new['failed_gates'],'binary_source_binding':binding,
            'scientific_acceptance':False,'upload_or_publication':False}
    with output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({k:result[k] for k in ['verified','cases','numerical_files_compared','all_numerical_files_bitwise_equal','gates_identical']}))
    return gate_same and not different


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--before',type=Path,required=True)
    parser.add_argument('--after',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();raise SystemExit(0 if audit(args.before,args.after,args.output) else 2)
