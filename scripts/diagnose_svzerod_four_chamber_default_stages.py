#!/usr/bin/env python3
"""Post-hoc endpoint and generalized-alpha stage diagnostics for default output."""
import argparse
import json
import math
from pathlib import Path

from run_svzerod_four_chamber import CASE_SHA, MODULE_SHA, digest, read_csv
from audit_svzerod_four_chamber_fields import CHAMBER_PRESSURES, VALVE_FIELDS, chamber_pressure, valve_residual


def stage_report(groups,case,intervals):
    if len(groups)!=48 or any(len(v)!=intervals+1 for v in groups.values()):raise ValueError('trace shape')
    period=case['simulation_parameters']['cardiac_period'];alpha=1/(1+.5)
    chambers={x['name']:x for x in case['chambers']};valves={x['name']:x for x in case['valves']}
    if set(chambers)!=set(CHAMBER_PRESSURES) or set(valves)!=set(VALVE_FIELDS):raise ValueError('case model')
    report={'chambers':{},'valves':{}}
    for name,pkey in CHAMBER_PRESSURES.items():
        pressure=groups[pkey];volume=groups['Vc:'+name];endpoint=stage=0.;scale=1.
        for i in range(1,intervals+1):
            old_t,p0=pressure[i-1];t,p1=pressure[i];v0=volume[i-1][1];v1=volume[i][1]
            if abs(old_t-(i-1)*period/intervals)>1e-9 or abs(t-i*period/intervals)>1e-9:raise ValueError('time grid')
            ep=chamber_pressure(t,period,chambers[name],v1)
            st=chamber_pressure(old_t+alpha*(t-old_t),period,chambers[name],v0+alpha*(v1-v0))
            endpoint=max(endpoint,abs(p1-ep));stage=max(stage,abs(p0+alpha*(p1-p0)-st));scale=max(scale,abs(p1),abs(ep))
        report['chambers'][name]={'maximum_endpoint_residual':endpoint,'maximum_stage_residual':stage,'pressure_scale':scale}
    for name,(up,down,flow) in VALVE_FIELDS.items():
        endpoint=stage=0.;scale=1.;wrong=0
        for i in range(1,intervals+1):
            u0,u1=groups[up][i-1][1],groups[up][i][1]
            d0,d1=groups[down][i-1][1],groups[down][i][1]
            q0,q1=groups[flow][i-1][1],groups[flow][i][1]
            endpoint=max(endpoint,abs(valve_residual(u1,d1,q1,valves[name])))
            stage=max(stage,abs(valve_residual(u0+alpha*(u1-u0),d0+alpha*(d1-d0),q0+alpha*(q1-q0),valves[name])))
            scale=max(scale,abs(u1),abs(d1));wrong+=int((u1-d1)*q1<0.)
        report['valves'][name]={'maximum_endpoint_residual':endpoint,'maximum_stage_residual':stage,
                                'pressure_scale':scale,'opposing_endpoint_count':wrong}
    if any(not math.isfinite(v) for section in report.values() for item in section.values() for v in item.values()):
        raise ValueError('nonfinite diagnostic')
    return report


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('source',type=Path);p.add_argument('module',type=Path)
    p.add_argument('baseline_directory',type=Path);p.add_argument('new_output',type=Path);args=p.parse_args()
    if args.new_output.exists():raise SystemExit('refusing to overwrite')
    root=Path(__file__).resolve().parent.parent;receipt_path=root/'docs/evidence/svzerod-four-chamber-baseline.json'
    receipt=json.loads(receipt_path.read_text());casepath=args.source/'tests/cases/piecewise_Chamber_and_Valve.json'
    if digest(casepath)!=CASE_SHA or digest(args.module)!=MODULE_SHA:raise SystemExit('source or module hash mismatch')
    case=json.loads(casepath.read_text())
    if case['simulation_parameters'].get('rho_infty',.5)!=.5:raise SystemExit('unexpected spectral radius')
    result={'schema':'heart-svzerod-four-chamber-default-stage-v1',
            'scope':'post-hoc default solver endpoint versus reconstructed stage; not a preregistered gate or clinical validation',
            'case_sha256':CASE_SHA,'module_sha256':MODULE_SHA,'baseline_receipt_sha256':digest(receipt_path),
            'integrator_source_sha256':digest(args.source/'src/algebra/Integrator.cpp'),
            'script_sha256':digest(Path(__file__)),'rho_infty':.5,'alpha_f':1/1.5,'runs':[]}
    for label,intervals in [('published',688),('fine',1376)]:
        csvpath=args.baseline_directory/f'{label}.csv'
        if digest(csvpath)!=receipt['artifacts_sha256'][f'{label}.csv']:raise SystemExit('baseline output hash mismatch')
        groups,_=read_csv(csvpath,intervals+1)
        result['runs'].append({'label':label,'intervals_per_cycle':intervals,'csv_sha256':digest(csvpath),
                               'diagnostics':stage_report(groups,case,intervals)})
    with args.new_output.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps({r['label']:{'max_valve_endpoint_residual':max(x['maximum_endpoint_residual'] for x in r['diagnostics']['valves'].values()),
                                 'max_valve_stage_residual':max(x['maximum_stage_residual'] for x in r['diagnostics']['valves'].values())}
                      for r in result['runs']},sort_keys=True))


if __name__=='__main__':main()
