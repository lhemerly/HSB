#!/usr/bin/env python3
"""Compare retained non-stabilized synthetic 1D pressure profiles at common times."""
import json
import sys
from pathlib import Path
import audit_svoned_pulse

if len(sys.argv) not in (5,7):
    raise SystemExit('usage: compare_svoned_small_step_temporal.py RUN_A RUN_B HEART_JSON NEW_REPORT [STEPS_A STEPS_B]')
a,b,heart,out=map(Path,sys.argv[1:5])
steps_a,steps_b=(int(sys.argv[5]),int(sys.argv[6])) if len(sys.argv)==7 else (3200,6400)
for path,steps in ((a,steps_a),(b,steps_b)):
    result=audit_svoned_pulse.audit(path,heart,200,steps)
    if not all(result['checks'].values()): raise ValueError('pulse comparison precheck failed')

def field(path,name):
    return [[float(x) for x in line.split()] for line in (path/f'results_pulse_seg0_{name}.dat').read_text().splitlines()]
p1,p2=field(a,'pressure'),field(b,'pressure')
q1,q2=field(a,'flow'),field(b,'flow')
maxp=max((abs(p1[i][j]-p2[i][j])*.1,i,j) for i in range(201) for j in range(21))
maxq=max((abs(q1[i][j]-q2[i][j])*1e-6,i,j) for i in range(201) for j in range(21))
r={'pressure_max_pa':maxp[0],'pressure_node':maxp[1],'pressure_time_s':maxp[2]*.005,'flow_max_m3_s':maxq[0],'flow_node':maxq[1],'flow_time_s':maxq[2]*.005,'checks':{'pressure_difference_below_0_1_pa':maxp[0]<.1}}
with out.open('x') as f:json.dump(r,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
print(json.dumps(r,sort_keys=True))
if not all(r['checks'].values()):raise SystemExit('native temporal gate failed; report retained')
