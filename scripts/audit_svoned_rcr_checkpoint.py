#!/usr/bin/env python3
"""Compare experimental checkpoint traces to separate unpatched fresh runs."""
import argparse
import json
import math
from pathlib import Path


def records(directory,name,marker,expected):
    text=(directory/f'svoned-checkpoint-{name}-v1.log').read_text()
    rows=[json.loads(line.split(marker,1)[1]) for line in text.splitlines() if marker in line]
    if len(rows)!=expected or 'checkpoint probe error:' in text or 'replay error:' in text:raise ValueError('incomplete or failed run')
    return rows,text


def audit(directory):
    base,_=records(directory,'patched-baseline','SVONED_CHECKPOINT ',4)
    trials,log=records(directory,'patched-trials','SVONED_CHECKPOINT ',4)
    ref,_=records(directory,'original-fresh-rcr','SVONED_REPLAY ',4)
    resistance,_=records(directory,'patched-resistance','SVONED_CHECKPOINT ',4)
    resistance_ref,_=records(directory,'original-fresh-resistance','SVONED_REPLAY ',4)
    memory,_=records(directory,'patched-trials','SVONED_MEMORY ',6)
    fail,fail_log=records(directory,'patched-nonconverge','SVONED_NONCONVERGE ',1)
    if fail[0]['error_code']!=-1 or 'Newton not converged' not in fail_log:raise ValueError('nonconvergence did not propagate')
    for label in ('patched-baseline','patched-trials','patched-resistance','original-fresh-rcr','original-fresh-resistance'):
        if 'Newton not converged' in (directory/f'svoned-checkpoint-{label}-v1.log').read_text():raise ValueError('unexpected nonconvergence')
    for group in (base,trials,ref,resistance,resistance_ref):
        for i,x in enumerate(group):
            if x['index']!=i or len(x['solution'])!=102 or not all(math.isfinite(v) for v in x['solution']+[x['boundary']]):raise ValueError('invalid trace')
    def difference(a,b):
        area=max(abs(x-y) for u,v in zip(a,b) for x,y in zip(u['solution'][::2],v['solution'][::2]))
        flow=max(abs(x-y) for u,v in zip(a,b) for x,y in zip(u['solution'][1::2],v['solution'][1::2]))
        bc=max(abs(u['boundary']-v['boundary']) for u,v in zip(a,b))
        return {'max_area_cm2':area,'max_flow_cm3_s':flow,'max_boundary_dyn_cm2':bc,
                'passes':area<=1e-10 and flow<=1e-8 and bc<=1e-8}
    for i,x in enumerate(memory):
        if x['step']!=i//2+1 or len(x['saved'])!=2 or len(x['trial'])!=2 or len(x['restored'])!=2:raise ValueError('invalid memory record')
        if not all(math.isfinite(v) for k in ('saved','trial','restored') for v in x[k]):raise ValueError('nonfinite memory')
    checks={'restores_memory_exactly':all(x['saved']==x['restored'] for x in memory),
            'trial_changes_memory':all(x['saved']!=x['trial'] for x in memory),
            'nonconvergence_returns_error':True}
    return {'comparisons':{'rcr_baseline_vs_fresh':difference(base,ref),
                           'rcr_rejected_trials_vs_fresh':difference(trials,ref),
                           'resistance_vs_fresh':difference(resistance,resistance_ref)},
            'checks':checks,'memory_records':memory,'nonconvergence_error_code':fail[0]['error_code']}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('log_directory',type=Path);p.add_argument('new_report',type=Path)
    a=p.parse_args();r=audit(a.log_directory)
    with a.new_report.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(r,sort_keys=True))
    if not all(r['checks'].values()) or not all(x['passes'] for x in r['comparisons'].values()):raise SystemExit('checkpoint validation failed')

if __name__=='__main__':main()
