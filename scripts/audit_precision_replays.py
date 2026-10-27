#!/usr/bin/env python3
"""Verify exact numerical replay after source-only portability edits."""
import argparse,hashlib,json
from pathlib import Path


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main(before,after,out):
    old=json.loads((before/'results.json').read_text());new=json.loads((after/'results.json').read_text())
    assert old['completed'] and new['completed'] and old['schema']==new['schema']
    a={r['name']:r for r in old['runs']};b={r['name']:r for r in new['runs']};assert set(a)==set(b)
    count=0;differences=[]
    for name in sorted(a):
        assert a[name]['initial_sha256']==b[name]['initial_sha256']
        for filename in ['trial.f64','velocity.f64','density.f64']+(['shifted.f32'] if (before/name/'shifted.f32').exists() else []):
            d1=sha(before/name/filename);d2=sha(after/name/filename);count+=1
            assert d1==a[name]['output_sha256'][filename] and d2==b[name]['output_sha256'][filename]
            if d1!=d2:differences.append(name+'/'+filename)
    metrics_equal=old['metrics']==new['metrics'];gates_equal=old.get('gates')==new.get('gates') and old.get('passed_all_declared_gates')==new.get('passed_all_declared_gates')
    result={'schema':'hemo-precision-replay-audit-v1','verified':not differences and metrics_equal and gates_equal,
      'script_sha256':sha(__file__),'before_results_sha256':sha(before/'results.json'),'after_results_sha256':sha(after/'results.json'),
      'cases':len(a),'files_compared':count,'different_files':differences,'metrics_identical':metrics_equal,'gates_identical':gates_equal}
    with out.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps(result));return result['verified']

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--before',type=Path,required=True);p.add_argument('--after',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    raise SystemExit(0 if main(a.before,a.after,a.output) else 2)
