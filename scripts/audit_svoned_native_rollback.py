#!/usr/bin/env python3
"""Audit recorded native-interface rollback trials and controls."""
import argparse
import json
import math
from pathlib import Path

CONFIGS=('rcr-two','one-substep','resistance')
ARMS=('baseline','same','perturbed')


def parse(path,arm):
    text=path.read_text()
    if 'probe error:' in text:raise ValueError('probe failure')
    nonconvergence_count=text.count('Error: Newton not converged')
    rows=[json.loads(x.split('SVONED_PROBE ',1)[1]) for x in text.splitlines() if 'SVONED_PROBE ' in x]
    if len(rows)!=1:raise ValueError('missing or duplicate result')
    x=rows[0]
    if x['arm']!=arm or x['size']!=102 or len(x['saved'])!=102 or len(x['solution'])!=102:raise ValueError('wrong arm or size')
    if not all(math.isfinite(v) for v in x['saved']+x['solution']+[x['boundary'],x['reset_error']]):raise ValueError('nonfinite output')
    if x['reset_error']!=0 or abs(x['solution'][1]-20.)>1e-12:raise ValueError('reset or inlet check failed')
    x['nonconvergence_count']=nonconvergence_count
    return x


def audit(directory):
    result={}
    for config in CONFIGS:
        rows={arm:parse(directory/f'svoned-native-readback-{config}-{arm}-v1.log',arm) for arm in ARMS}
        base=rows['baseline']
        if any(rows[arm]['saved']!=base['saved'] for arm in ARMS):raise ValueError('inconsistent first window')
        comparisons={}
        for arm in ARMS[1:]:
            x=rows[arm];a=max(abs(x['solution'][i]-base['solution'][i]) for i in range(0,102,2))
            q=max(abs(x['solution'][i]-base['solution'][i]) for i in range(1,102,2))
            b=abs(x['boundary']-base['boundary'])
            comparisons[arm]={'max_area_cm2':a,'max_flow_cm3_s':q,'boundary_dyn_cm2':b,
                              'passes':a<=1e-10 and q<=1e-8 and b<=1e-8 and base['nonconvergence_count']==0 and x['nonconvergence_count']==0}
        result[config]={'reset_readback_exact':True,'saved_first_window_identical':True,
                        'baseline_boundary_dyn_cm2':base['boundary'],
                        'nonconvergence_counts':{arm:rows[arm]['nonconvergence_count'] for arm in ARMS},
                        'comparisons':comparisons}
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('log_directory',type=Path);p.add_argument('new_report',type=Path)
    a=p.parse_args();r=audit(a.log_directory)
    with a.new_report.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(r,sort_keys=True))
    if not all(x['passes'] for c in r.values() for x in c['comparisons'].values()):raise SystemExit('native rollback gate failed')

if __name__=='__main__':main()
