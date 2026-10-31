#!/usr/bin/env python3
"""Compare binary64 Olufsen pressure evaluations to a high-precision reference."""
import argparse
from decimal import Decimal as D, localcontext
import json
import math
from pathlib import Path


def audit(path):
    rows=[json.loads(x.split('PRESSURE_AREA ',1)[1]) for x in path.read_text().splitlines() if 'PRESSURE_AREA ' in x]
    if len(rows)!=55:raise ValueError('incomplete pressure grid')
    max_old=D(0);max_new=D(0);max_wide=D(0);near_count=0;worse=0
    with localcontext() as ctx:
        ctx.prec=70
        for v in rows:
            if not all(math.isfinite(v[k]) for k in ('area','stiffness','original','stable')) or v['area']<=0 or v['stiffness']<=0:raise ValueError('invalid pressure record')
            a=D.from_float(v['area']);k=D.from_float(v['stiffness']);truth=k*(1-(1/a).sqrt())
            old=abs(D.from_float(v['original'])-truth);new=abs(D.from_float(v['stable'])-truth)
            if abs(a-1)<=D('1.00001e-8'):
                near_count+=1;max_old=max(max_old,old);max_new=max(max_new,new)
                worse+=new>old+D('1e-15')
            else:max_wide=max(max_wide,new/abs(k))
    checks={'near_grid_count':near_count==47,'no_worse_near':worse==0,'near_absolute':max_new<D('1e-4'),'wide_scaled':max_wide<D('1e-14')}
    return {'checks':checks,'max_original_near_error_dyn_cm2':float(max_old),'max_stable_near_error_dyn_cm2':float(max_new),'max_wide_scaled_error':float(max_wide),'rows':len(rows)}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('log',type=Path);p.add_argument('new_report',type=Path)
    a=p.parse_args();r=audit(a.log)
    with a.new_report.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(r,sort_keys=True))
    if not all(r['checks'].values()):raise SystemExit('pressure precision gate failed')

if __name__=='__main__':main()
