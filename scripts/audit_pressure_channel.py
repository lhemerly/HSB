#!/usr/bin/env python3
"""Independent SI ledger and archived-array audit of pressure-channel replay."""
import argparse
import json
import math
from pathlib import Path

import numpy as np
import audit_pressure_boundary as prior

STEADY=Path('data/direct-flow-validation/pressure-boundary-v2')
PULSE=Path('data/direct-flow-validation/pulsatile-pressure-v2')


def main(root):
    result=json.loads((root/'results.json').read_text());old=json.loads((STEADY/'results.json').read_text());pulse=json.loads((PULSE/'results.json').read_text())
    issues=[];rows=[]
    if not result['passed'] or result['steady_results_sha256']!=prior.sha(STEADY/'results.json') or result['pulsatile_results_sha256']!=prior.sha(PULSE/'results.json'):
        issues.append('campaign provenance')
    if prior.sha(root/'pressure-channel')!=result['binary_sha256']:issues.append('binary hash')
    for p,digest in result['source_sha256'].items():
        if prior.sha(root/'sources'/p)!=digest or prior.sha(Path(p))!=digest:issues.append('source '+p)
    original={r['name']:r for r in old['runs']};pulses={r['name']:r for r in pulse['runs'] if r['name'].startswith('cpu-')}
    for row in result['cases']:
        name=row['name'];folder=root/name;data=json.loads((folder/'report.json').read_text());n=data['n'];steps=data['steps'];dt=data['timestep_s'];h=data['spacing_m']
        if name=='preflight':source=PULSE/'preflight-cpu';archived=pulse['preflight']['cpu']
        elif name.startswith('steady-'):key=name[len('steady-'):];source=STEADY/key;archived=original[key]
        else:key=name[len('pulse-'):];source=PULSE/key;archived=pulses[key]
        for file in ('initial.f32','final.f32'):
            if prior.sha(source/file)!=archived['files'][file]:issues.append('archive hash '+name+' '+file)
        initial=prior.arrays(folder/'initial.f32',n)+prior.W;final=prior.arrays(folder/'final.f32',n)+prior.W
        mass0=float(initial[:,:,1:-1].sum()*1060.*h**3);mass1=float(final[:,:,1:-1].sum()*1060.*h**3);exchange=data['exchanges']
        total=math.fsum(e['inlet_outward_mass_kg']+e['outlet_outward_mass_kg']-e['collision_mass_change_kg'] for e in exchange)
        residual=mass1-mass0+total;original_report=archived['report'];scale=1060.*h**3
        record=[math.fsum(e['inlet_outward_mass_kg'] for e in exchange),math.fsum(e['outlet_outward_mass_kg'] for e in exchange),math.fsum(e['collision_mass_change_kg'] for e in exchange)]
        expected=[-original_report['inward_left_total_lattice']*scale,-original_report['inward_right_total_lattice']*scale,original_report['collision_change_total_lattice']*scale]
        signed_error=max(abs(x-y) for x,y in zip(record,expected))
        schedule=folder/'pressure_schedule.f32'
        if name.startswith('steady-'):
            expected_schedule=np.full(steps,original_report['boundary_density_delta_f32'],dtype='<f4');matches=np.array_equal(np.fromfile(schedule,dtype='<f4'),expected_schedule)
        else:matches=prior.sha(schedule)==prior.sha(source/'pressure_schedule.f32')
        checks={'input':prior.sha(folder/'initial.f32')==prior.sha(source/'initial.f32'),
           'exact_final':prior.sha(folder/'final.f32')==prior.sha(source/'final.f32'),
           'report':prior.sha(folder/'report.json')==row['report_sha256'],'schedule':bool(matches),
           'mass':abs(mass0-data['initial_interior_mass_kg'])<1e-12 and abs(mass1-data['final_interior_mass_kg'])<1e-12,
           'balance':abs(residual)/mass0<=1e-8 and abs(residual-data['mass_balance_residual_kg'])<1e-12,
           'signed_exchanges':signed_error<=1e-12,'time':len(exchange)==steps and all(abs(e['end_time_s']-(k+1)*dt)<1e-14 for k,e in enumerate(exchange)),
           'resource':row['resource_passed']}
        checks={k:bool(v) for k,v in checks.items()}
        if not all(checks.values()):issues.append('case '+name)
        rows.append({'name':name,'checks':checks,'mass_balance_relative':float(abs(residual)/mass0),'signed_exchange_max_error_kg':signed_error})
    if len(rows)!=24 or len({r['name'] for r in rows})!=24:issues.append('case count')
    return {'schema':'pressure-channel-independent-audit-v1','passed':not issues,'issues':issues,'cases':rows,
       'results_sha256':prior.sha(root/'results.json'),'script_sha256':prior.sha(Path(__file__)),'clinical_acceptance':False}


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=main(a.input)
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(r,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':r['passed'],'issues':r['issues'],'cases':len(r['cases'])}),flush=True)
    raise SystemExit(0 if r['passed'] else 2)
