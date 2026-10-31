#!/usr/bin/env python3
"""Independently recompute fixed-grid coupled 1D temporal differences."""
import argparse
from decimal import Decimal
import json
from pathlib import Path

D=Decimal


def audit(data):
    runs=data['runs']
    if len(runs)!=3 or [r['steps'] for r in runs]!=[2,4,8]:raise ValueError('refinement runs')
    areas=[];flows=[];pressures=[];checks={'time':True,'window_gates':True,'thresholds':True,'reduction':True,'reported':True}
    for r in runs:
        a=[D(str(x)) for x in r['areas']];q=[D(str(x)) for x in r['flows']];pc=D(str(r['capacitor_pressure']))
        if len(a)!=20 or len(q)!=20 or len(r['windows'])!=r['steps'] or any(not v.is_finite() for v in a+q+[pc]):
            raise ValueError('invalid final fields')
        if abs(D(str(r['time']))-D('0.0002'))>=D('1e-15'):checks['time']=False
        for w in r['windows']:
            v,f,n=(D(str(w[k])) for k in ('volume_error','flow_error','network_balance'))
            if not all(x.is_finite() for x in (v,f,n)):raise ValueError('nonfinite window')
            checks['window_gates'] &= abs(v)<=D('1e-14') and abs(f)<=D('2e-9') and abs(n)<=D('1e-13') and 1<=w['iterations']<=32
        areas.append(a);flows.append(q);pressures.append(pc)
    ascale=max(D('1e-4'),*(abs(v) for v in areas[2]));qscale=max(D('1e-8'),*(abs(v) for v in flows[2]));pscale=max(D(1),abs(pressures[2]))
    delta=lambda a,b,s:max(abs(x-y)/s for x,y in zip(a,b))
    m={'area_coarse':delta(areas[0],areas[1],ascale),'area_fine':delta(areas[1],areas[2],ascale),
       'flow_coarse':delta(flows[0],flows[1],qscale),'flow_fine':delta(flows[1],flows[2],qscale),
       'pc_coarse':abs(pressures[0]-pressures[1])/pscale,'pc_fine':abs(pressures[1]-pressures[2])/pscale}
    checks['thresholds'] &= m['area_fine']<D('1e-4') and m['flow_fine']<D('0.05') and m['pc_fine']<D('1e-3')
    checks['reduction'] &= all(m[k+'_fine']<m[k+'_coarse'] for k in ('area','flow','pc'))
    checks['reported'] &= all(abs(m[k]-D(str(data[k])))<D('1e-12') for k in m)
    return {'checks':checks,'metrics':{k:float(v) for k,v in m.items()},
            'scales':{'area':float(ascale),'flow':float(qscale),'capacitor_pressure':float(pscale)}}


def read_record(path):
    matches=[json.loads(line.split('REFINEMENT ',1)[1],parse_float=Decimal)
             for line in path.read_text().splitlines() if 'REFINEMENT ' in line]
    if len(matches)!=1:raise ValueError('expected one refinement record')
    return matches[0]


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('test_log',type=Path);p.add_argument('new_report',type=Path)
    args=p.parse_args();result=audit(read_record(args.test_log))
    with args.new_report.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['checks'],sort_keys=True))
    if not all(result['checks'].values()):raise SystemExit('refinement audit failed')


if __name__=='__main__':main()
