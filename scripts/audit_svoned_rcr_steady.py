#!/usr/bin/env python3
"""Audit final upstream tube-RCR profiles against Heart and rigid theory."""
import argparse
import json
import math
import re
from pathlib import Path


def field(path):
    rows=[[float(x) for x in line.split()] for line in path.read_text().splitlines() if line.strip()]
    if len(rows)!=51 or any(len(row)!=2 for row in rows):raise ValueError('expected 51 nodes and two output columns')
    if not all(math.isfinite(v) for row in rows for v in row):raise ValueError('non-finite upstream output')
    # Columns are saved output states, not spatial coordinates or time metadata.
    return [row[-1] for row in rows]


def compare(directory,heart_log,matched=False):
    log=(directory/'oned.log').read_text()
    error_count=sum(1 for line in log.splitlines() if re.match(r'^\s*error:',line,re.I))
    log_gates={'no_solver_error_lines':error_count==0,'completed': 'Completed!' in log}
    prefix='results_tube_rcr_seg0_'
    p=[v*0.1 for v in field(directory/(prefix+'pressure.dat'))]
    q_cgs=field(directory/(prefix+'flow.dat'))
    q=[v*1e-6 for v in q_cgs]
    area=field(directory/(prefix+'area.dat'))
    records=[json.loads(line.split('SVONED_HEART ',1)[1]) for line in heart_log.read_text().splitlines() if 'SVONED_HEART ' in line]
    if len(records)!=1:raise ValueError('expected one Heart record')
    h=records[0];cells=h['cells']
    expected=(4/3)*(1e15*math.exp(-20*math.sqrt(1/math.pi))+1e9)*0.1
    if matched and not math.isclose(h.get('stiffness_pa',float('nan')),expected,rel_tol=1e-14,abs_tol=0):raise ValueError('mismatched reference stiffness')
    if len(cells)!=50 or not math.isclose(h['time'],0.005,rel_tol=0,abs_tol=1e-12):raise ValueError('invalid Heart record')
    numbers=[v for cell in cells for v in cell.values()]+[h[k] for k in ('time','capacitor_pressure','outlet_flow','outlet_pressure','volume_balance')]
    if not all(math.isfinite(v) for v in numbers):raise ValueError('non-finite Heart output')
    qref=1e-4; pscale=1100.5309649
    rigid=lambda x:qref*(1e7+8*math.pi*0.004*(0.1-x)/1e-8)
    upstream={'inlet_pressure':abs(p[0]-1100.530965)/1100.530965<1e-7,
              'outlet_pressure':abs(p[-1]-1000.)/1000.<1e-8,
              'outlet_flow':abs(q_cgs[-1]-100.)<=max(100.*1e-16,1e-8),
              'outlet_area':abs(area[-1]-1.)<1e-5}
    def maxerr(values,ref,scale):return max(abs(a-b)/scale for a,b in zip(values,ref))
    hc_p=[c['pressure'] for c in cells];hc_q=[c['flow'] for c in cells]
    ext_p=[(p[i]+p[i+1])/2 for i in range(50)];ext_q=[(q[i]+q[i+1])/2 for i in range(50)]
    theory=[rigid(0.1*(i+0.5)/50) for i in range(50)]
    errors={'pressure_vs_external':maxerr(hc_p,ext_p,pscale),'flow_vs_external':maxerr(hc_q,ext_q,qref),
            'pressure_vs_rigid':maxerr(hc_p,theory,pscale),'flow_vs_rigid':maxerr(hc_q,[qref]*50,qref),
            'capacitor':abs(h['capacitor_pressure']-500.)/500.,'volume_balance_m3':abs(h['volume_balance'])}
    gates={k:v<0.01 for k,v in errors.items() if k!='volume_balance_m3'}
    gates['volume_balance_m3']=errors['volume_balance_m3']<1e-13
    return {'upstream_log_gates':log_gates,'upstream_error_line_count':error_count,'upstream_endpoint_gates':upstream,'comparison_gates':gates,'errors':errors,
            'upstream_endpoints_si':{'inlet_pressure_pa':p[0],'outlet_pressure_pa':p[-1],'outlet_flow_m3_s':q[-1]},
            'heart_terminal':{k:h[k] for k in ('time','capacitor_pressure','outlet_pressure','outlet_flow','steps','attempts')},
            'upstream_output_columns':'initial and final saved states; not time coordinates'}


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('upstream_output',type=Path);parser.add_argument('heart_log',type=Path);parser.add_argument('new_report',type=Path);parser.add_argument('--matched',action='store_true')
    a=parser.parse_args();result=compare(a.upstream_output,a.heart_log,a.matched)
    with a.new_report.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result,sort_keys=True))
    if not all(result['upstream_log_gates'].values()) or not all(result['upstream_endpoint_gates'].values()) or not all(result['comparison_gates'].values()):raise SystemExit('comparison failed')

if __name__=='__main__':main()
