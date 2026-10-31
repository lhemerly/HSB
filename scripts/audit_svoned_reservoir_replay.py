#!/usr/bin/env python3
"""Verify accepted coupled windows against unpatched fresh-process replay."""
import argparse
import json
import math
from pathlib import Path


def audit(coupled_log,replay_log):
    lines=coupled_log.read_text().splitlines()
    configs=[json.loads(l.split('COUPLED_CONFIG ',1)[1]) for l in lines if 'COUPLED_CONFIG ' in l]
    if len(configs)!=1:raise ValueError('invalid configuration')
    expected=configs[0].get('windows',100)
    if expected not in (100,200,400):raise ValueError('invalid window count')
    coupled=[json.loads(l.split('COUPLED_WINDOW ',1)[1]) for l in lines if 'COUPLED_WINDOW ' in l]
    text=replay_log.read_text()
    if 'Newton not converged' in text or 'replay error:' in text:raise ValueError('native replay failure')
    replay=[json.loads(l.split('SVONED_REPLAY ',1)[1]) for l in text.splitlines() if 'SVONED_REPLAY ' in l]
    if len(coupled)!=expected or len(replay)!=32:raise ValueError('incomplete comparison')
    max_area=max_flow=max_pressure=0.
    for i,(c,r) in enumerate(zip(coupled[:32],replay)):
        n=c['native1'];v=n[3];w=r['solution']
        if c['step']!=i+1 or r['index']!=i or len(v)!=102 or len(w)!=102:raise ValueError('invalid comparison shape')
        if not all(math.isfinite(x) for x in v+w+[n[0],n[2],r['time'],r['boundary']]):raise ValueError('nonfinite')
        if abs(n[0]-r['time'])>1e-12:raise ValueError('time mismatch')
        max_area=max(max_area,max(abs(x-y) for x,y in zip(v[::2],w[::2])))
        max_flow=max(max_flow,max(abs(x-y) for x,y in zip(v[1::2],w[1::2])))
        max_pressure=max(max_pressure,abs(n[2]-r['boundary']))
    return {'windows':32,'max_area_cm2':max_area,'max_flow_cm3_s':max_flow,'max_pressure_dyn_cm2':max_pressure,
            'exact':max_area==max_flow==max_pressure==0.}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('coupled',type=Path);p.add_argument('replay',type=Path);p.add_argument('new_report',type=Path)
    a=p.parse_args();r=audit(a.coupled,a.replay)
    with a.new_report.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(r,sort_keys=True))
    if not r['exact']:raise SystemExit('fresh replay did not match')

if __name__=='__main__':main()
