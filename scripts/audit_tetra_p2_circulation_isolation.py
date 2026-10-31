#!/usr/bin/env python3
"""Compare synthetic isolated and coupled startup histories, without an exact-solution claim."""
import json
import math
import sys
from pathlib import Path

FIELDS = ['solid_displacement_m', 'solid_velocity_m_s', 'fluid_velocity_m_s', 'fluid_pressure_pa', 'circulation_pressure_pa']

def flatten(x):
    if isinstance(x, list):
        for y in x:
            yield from flatten(y)
    else:
        yield float(x)

def difference(a, b):
    a, b = list(flatten(a)), list(flatten(b))
    if not a or len(a) != len(b) or not all(map(math.isfinite, a + b)):
        raise ValueError('invalid comparison arrays')
    return max(abs(x-y) for x,y in zip(a,b))

def changes(cases):
    return {field: [difference(x['result'][field],y['result'][field]) for x,y in zip(cases,cases[1:])] for field in FIELDS}

def check_cases(cases, expected_steps):
    if [c['steps'] for c in cases] != expected_steps:
        raise ValueError('missing case')
    steps=[]
    for c in cases:
        rows=c['result']['steps']
        if len(rows)!=c['steps'] or abs(c['result']['time_s']-0.0004)>1e-14:
            raise ValueError('invalid endpoint')
        for r in rows:
            if abs(r['volume_change_m3'])>1e-18 or abs(r['source_residual_m3'])>1e-18 or abs(r['pressure_residual_pa'])>1e-5:
                raise ValueError('ledger tolerance exceeded')
            for a,b,v in zip(r['source_start_m3_s'],r['source_end_m3_s'],r['relative_volume_m3']):
                if abs((a+b)*0.5*c['dt_s']-v)>1e-25:
                    raise ValueError('source integral mismatch')
        steps.append(sum(r['accepted_network_steps'] for r in rows))
    return steps

def pressure_history(c):
    rows=c['result']['steps']
    if c['time_scheme']!='Midpoint': return None
    extrapolation=0.0
    for r in rows:
        old,stage,end=r['old_fluid_pressure_pa'],r['stage_fluid_pressure_pa'],r['endpoint_fluid_pressure_pa']
        extrapolation=max(extrapolation,max(abs(a-2*b+z) for a,b,z in zip(end,stage,old)))
    if len(rows)<3: return {'maximum_extrapolation_identity_error_pa':extrapolation}
    endpoint=[r['endpoint_fluid_pressure_pa'] for r in rows]
    stage=[r['stage_fluid_pressure_pa'] for r in rows]
    def second_max(series):
        return max(abs(a-2*b+c) for x,y,z in zip(series,series[1:],series[2:]) for a,b,c in zip(x,y,z))
    return {'maximum_extrapolation_identity_error_pa':extrapolation,
            'maximum_endpoint_second_difference_pa':second_max(endpoint),
            'maximum_stage_second_difference_pa':second_max(stage)}

def main():
    root=Path(sys.argv[1]); prior=Path(sys.argv[2]); destination=Path(sys.argv[3])
    control=json.loads((root/'control.json').read_text())['cases']
    midpoint=json.loads((root/'midpoint.json').read_text())['cases']
    backward=json.loads((root/'backward.json').read_text())['cases']
    fine=[json.loads((root/f'fine-{n}.json').read_text())['cases'][0] for n in [8,16,32,64]]
    old=[x for x in json.loads(prior.read_text())['cases'] if x['profile']=='Linear']
    if [x['outer_steps'] for x in control]!=[1,2,4,8,16,32,64,128]: raise ValueError('invalid control resolutions')
    numbers=check_cases(midpoint,[1,2,4,8,16]); be_numbers=check_cases(backward,[1,2,4,8,16]); fine_numbers=check_cases(fine,[8,16,32,64])
    cp=[c['pressure_pa'] for c in control]
    comparison=[difference(c['result']['circulation_pressure_pa'],d['pressure_pa']) for c,d in zip(old,control)]
    report={'scope':'synthetic startup; differences are not exact errors; zero-source control excludes FSI',
      'control':{'final_pressure_pa':cp, 'total_accepted_network_steps':[sum(r['network_steps'] for r in c['rows']) for c in control],
                 'successive_pressure_differences_pa':[difference(a,b) for a,b in zip(cp,cp[1:])],
                 'prior_coupled_minus_control_final_pressure_pa':comparison},
      'common_network_limit_s':0.000025,
      'midpoint':{'accepted_network_steps':numbers,'successive_differences':changes(midpoint), 'pressure_histories':[pressure_history(c) for c in midpoint]},
      'backward_euler':{'accepted_network_steps':be_numbers,'successive_differences':changes(backward)},
      'fine_midpoint':{'network_limit_s':0.00000625,'accepted_network_steps':fine_numbers,'successive_differences':changes(fine),
                       'pressure_histories':[pressure_history(c) for c in fine]},
      'discrete_ledger_checks_passed':True}
    destination.write_text(json.dumps(report,indent=2)+'\n')

if __name__=='__main__':main()
