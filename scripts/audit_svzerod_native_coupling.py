#!/usr/bin/env python3
"""Independently check a synthetic native-interface RCR trial record."""
import argparse
from decimal import Decimal, localcontext
import json
import math
from pathlib import Path

T0=1.9899999999999796
DT=.005
Q0=-6.2506662041472836e1
Q1=-6.2599344518688739e1
Q2=-6.2630248751732964e1


def exact_pressure(pc,q0,q1,dt):
    with localcontext() as ctx:
        ctx.prec=50
        pc,q0,q1,dt=map(lambda v:Decimal(str(v)),(pc,q0,q1,dt))
        rp,rd,c=Decimal('121'),Decimal('1212'),Decimal('0.00015')
        tau=rd*c;one=Decimal(1);x=one-(-dt/tau).exp()
        return float(pc*(one-x)+rd*(q0*x+(q1-q0)/dt*(dt-tau*x))+rp*q1)


def audit(data):
    indices=[data[k] for k in ('flow_index','pressure_index','capacitor_index')]
    if any(type(x) is not int for x in indices) or sorted(indices)!=[0,1,2]:raise ValueError('invalid variable mapping')
    flow,pressure,capacitor=indices
    fields={}
    for name in ('initial_y','initial_ydot','first_y','first_ydot','changed_y','changed_ydot',
                 'replayed_y','replayed_ydot','second_y','second_ydot'):
        fields[name]=data[name]
        if len(fields[name])!=3:raise ValueError('state size')
    for name in ('first_times','changed_times','replayed_times','second_times'):
        fields[name]=data[name]
        if len(fields[name])!=50:raise ValueError('time count')
    for name in ('first_solutions','changed_solutions','replayed_solutions','second_solutions'):
        fields[name]=data[name]
        if len(fields[name])!=150:raise ValueError('solution count')
    if any(not isinstance(x,(float,int)) or isinstance(x,bool) or not math.isfinite(x) for v in fields.values() for x in v):
        raise ValueError('nonfinite trial')
    def diff(a,b):return max(abs(x-y)/max(1.,abs(x)) for x,y in zip(a,b))
    replay=max(diff(fields['first_'+suffix],fields['replayed_'+suffix]) for suffix in ('times','solutions','y','ydot'))
    state_binding=max(diff(fields['first_solutions'][:3],fields['initial_y']),
                      diff(fields['first_solutions'][-3:],fields['first_y']),
                      diff(fields['changed_solutions'][:3],fields['initial_y']),
                      diff(fields['changed_solutions'][-3:],fields['changed_y']),
                      diff(fields['replayed_solutions'][:3],fields['initial_y']),
                      diff(fields['replayed_solutions'][-3:],fields['replayed_y']),
                      diff(fields['second_solutions'][:3],fields['first_y']),
                      diff(fields['second_solutions'][-3:],fields['second_y']))
    initial=[0.]*3;initial_dot=[0.]*3
    initial[flow],initial[pressure],initial[capacitor]=-62.506662304695681,-38067.539421845140,-30504.233282976966
    initial_dot[flow],initial_dot[pressure],initial_dot[capacitor]=-30.873806830951793,-252676.53962355386,-248940.80899699836
    initial_error=max(diff(initial,fields['initial_y']),diff(initial_dot,fields['initial_ydot']))
    time_error=max(abs(t-(T0+(DT if name=='second_times' else 0.)+DT*i/49))
                   for name in ('first_times','changed_times','replayed_times','second_times')
                   for i,t in enumerate(fields[name]))
    expected1=exact_pressure(fields['initial_y'][capacitor],Q0,Q1,DT)
    expected2=exact_pressure(fields['first_y'][capacitor],Q1,Q2,DT)
    errors=[abs(fields['first_y'][pressure]-expected1)/max(1.,abs(expected1)),
            abs(fields['second_y'][pressure]-expected2)/max(1.,abs(expected2))]
    response=abs(fields['first_y'][pressure]-fields['changed_y'][pressure])
    flow_error=max(abs(fields['first_y'][flow]-Q1),abs(fields['changed_y'][flow]+50.),abs(fields['second_y'][flow]-Q2))
    checks={'initial_state':initial_error<1e-12,'replay':replay<1e-12,'state_binding':state_binding<1e-12,
            'time_grid':time_error<1e-12,'boundary_flows':flow_error<1e-8,
            'changed_input_response':response>1.,'exact_first':errors[0]<1e-5,'exact_second':errors[1]<1e-5}
    return {'checks':checks,'replay_max_normalized_error':replay,'state_binding_max_normalized_error':state_binding,
            'time_max_absolute_error':time_error,'initial_max_normalized_error':initial_error,
            'boundary_flow_max_absolute_error':flow_error,'changed_input_pressure_difference':response,
            'exact_pressures':[expected1,expected2],'exact_pressure_normalized_errors':errors}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('trial',type=Path);p.add_argument('new_report',type=Path)
    args=p.parse_args();result=audit(json.loads(args.trial.read_text()))
    with args.new_report.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result['checks'],sort_keys=True))
    if not all(result['checks'].values()):raise SystemExit('native coupling audit failed')


if __name__=='__main__':main()
