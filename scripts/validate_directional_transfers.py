#!/usr/bin/env python3
"""Independent fixed-step validation of synthetic bidirectional 0D transfer."""
import argparse
import csv
import json
import math
import shutil
import subprocess
import time
from pathlib import Path

import validate_synthetic_shunt as common

PLAN=Path('docs/circuit-directional-transfers-plan.md')


def rhs(t,s):
    phase=t%1.0
    activation=math.sin(math.pi*phase/.5)**2 if phase<.5 else 0.
    p0=(1e8+9e8*activation)*(s[0]-1e-4)
    p1=(s[1]-1e-4)/1e-8
    d=p0-p1
    flow=d/(2e9 if d>=0 else 3e9)
    return [-flow,flow,max(flow,0.),max(-flow,0.)]


def reference(dt):
    per=round(.125/dt);state=[1.5e-4,1.5e-4,0.,0.];out=[state[:]]
    for i in range(per*16):
        t=i*dt;k1=rhs(t,state)
        k2=rhs(t+dt/2,[a+dt*b/2 for a,b in zip(state,k1)])
        k3=rhs(t+dt/2,[a+dt*b/2 for a,b in zip(state,k2)])
        k4=rhs(t+dt,[a+dt*b for a,b in zip(state,k3)])
        state=[a+dt*(b+2*c+2*d+e)/6 for a,b,c,d,e in zip(state,k1,k2,k3,k4)]
        if (i+1)%per==0:out.append(state[:])
    return out


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    paths=[PLAN,Path('scripts/validate_directional_transfers.py'),Path('scripts/validate_synthetic_shunt.py'),Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    for crate in ('hemo-core','hemo-solver-0d'):
        paths += [p for p in (Path('crates')/crate).rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    cmd=['cargo','+1.99.0','build','--release','-p','hemo-solver-0d','--example','directional_transfer_fixture','--locked','--offline']
    build=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=120,check=False)
    (out/'build.stdout').write_bytes(build.stdout);(out/'build.stderr').write_bytes(build.stderr)
    if build.returncode:raise RuntimeError('fixture build failed')
    exe=out/'directional-fixture';shutil.copy2('target/release/examples/directional_transfer_fixture',exe)
    run=common.execute([str(exe)],out/'adaptive.csv',out/'fixture.stderr',start+1800)
    if run['exit_code']!=0 or not run['resource_passed']:raise RuntimeError('fixture failed')
    with (out/'adaptive.csv').open() as f:rows=[[float(v) for v in row] for row in list(csv.reader(f))[1:]]
    coarse=reference(1e-4);fine=reference(5e-5)
    (out/'reference.json').write_text(json.dumps({'step_1e-4':coarse,'step_5e-5':fine},indent=2)+'\n')
    if len(rows)!=17:raise RuntimeError('fixture output count')
    ref_diff=max(abs(coarse[-1][j]-fine[-1][j]) for j in (2,3))
    adaptive_diff=max(abs(row[j+1]-fine[i][j]) for i,row in enumerate(rows) for j in (2,3))
    mass=max(abs(row[1]+row[2]-3e-4) for row in rows)
    balance=max(max(abs(row[1]-1.5e-4+row[3]-row[4]),abs(row[2]-1.5e-4-row[3]+row[4])) for row in rows)
    decrease=max(max(0.,rows[i-1][j]-rows[i][j]) for i in range(1,len(rows)) for j in (3,4))
    checks={'reference_refinement':ref_diff<=1e-10,'reference_agreement':adaptive_diff<=2e-10,
      'sample_times':all(abs(row[0]-i*.125)<=1e-15 for i,row in enumerate(rows)),
      'finite_positive':all(all(math.isfinite(x) for x in row) and min(row[1:3])>0 for row in rows),
      'mass_balance':mass<=1e-11 and balance<=1e-11,'directional_monotonicity':decrease<=1e-12,
      'both_directions_present':rows[-1][3]>1e-8 and rows[-1][4]>1e-8,'resource':run['resource_passed']}
    metrics={'reference_final_difference_m3':ref_diff,'adaptive_max_direction_difference_m3':adaptive_diff,
      'maximum_mass_error_m3':mass,'maximum_node_balance_error_m3':balance,'maximum_directional_decrease_m3':decrease,
      'final_forward_m3':rows[-1][3],'final_reverse_m3':rows[-1][4],'final_net_m3':rows[-1][3]-rows[-1][4]}
    assert all(common.sha(p)==h for p,h in hashes.items())
    report={'schema':'directional-transfers-verification-v1','passed':all(checks.values()),'checks':checks,'metrics':metrics,
      'source_sha256':hashes,'binary_sha256':common.sha(exe),'reference_sha256':common.sha(out/'reference.json'),
      'build_command':cmd,'run':run,'diagnostics':(out/'fixture.stderr').read_text().strip(),'wall_s':time.monotonic()-start,
      'clinical_acceptance':False,'patient_data':False}
    (out/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':report['passed'],'checks':checks,'metrics':metrics}),flush=True)
    return report['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
