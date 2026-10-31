#!/usr/bin/env python3
"""Reconstruct solid, volume and interface ledgers without re-solving the 1D network."""
import json,math,sys
from pathlib import Path

def audit(path):
    r=json.loads(path.read_text());assert r['schema']=='inertial-network-fixture-v1' and r['steps'] in (6,12,24)
    assert (r['duration'],r['network_maximum_step'],r['vessel_length'],r['vessel_cells'],r['coupling_resistance'],r['chamber_compliance'])==(.012,.000125,.01,16,5e6,1e-6)
    assert r['compliances']==[3.5e-7,7.5e-7] and r['unstressed_volumes']==[1e-4,1e-4]
    g=-1/6;E=1e6;nu=.3;lam=E*nu/((1+nu)*(1-2*nu));mu=E/(2*(1+nu));k=(lam+2*mu)/6;mass=1000/24;cc=1e-6;R=5e6;dt=r['dt'];assert abs(dt*r['steps']-.012)<1e-15 and abs(r['wall_gradient'][1][0]-g)<1e-14
    frames=r['history'];assert len(frames)==r['steps']+1
    maxima={key:0. for key in ('pressure_residual_pa','source_balance_m3','inventory_m3','interface_energy_j','wall_work_difference_j','solid_equilibrium_n','newmark_m','newmark_velocity','compartment_pressure_pa','reported_arithmetic')};max_flow=0.
    def take(key,value):maxima[key]=max(maxima[key],abs(value))
    def solid(row):
        u=row['displacement'][1][0];v=row['velocity'][1][0];a=row['acceleration'][1][0];p=row['cavity_pressure'];
        assert all(math.isfinite(x) for x in (u,v,a,p))
        take('solid_equilibrium_n',mass*a+k*u-g*p)
        take('reported_arithmetic',row['solid_kinetic']-.5*mass*v*v);take('reported_arithmetic',row['solid_strain']-.5*k*u*u);take('reported_arithmetic',row['chamber_energy']-.5*cc*p*p)
        assert abs(row['cavity_volume']-(1+g*u))<1e-12
        return u,v,a,p
    def circ(row):
        assert len(row['cells'])==16 and len(row['compartment_volumes'])==2 and len(row['compartment_pressures'])==2
        for vol,p,c,v0 in zip(row['compartment_volumes'],row['compartment_pressures'],r['compliances'],r['unstressed_volumes']):
            assert math.isfinite(vol) and vol>0 and math.isfinite(p);take('compartment_pressure_pa',p-(vol-v0)/c)
        for area,flow in row['cells']:
            assert math.isfinite(area) and area>0 and math.isfinite(flow)
        return sum(row['compartment_volumes'])+r['vessel_length']/16*sum(x[0] for x in row['cells'])
    first=frames[0];u0,v0,a0,p0=solid(first);circ0=circ(first);assert abs(p0-.1)<1e-14 and all(abs(x-y)<1e-10 for x,y in zip(first['compartment_pressures'],[.069,.531]));last=first
    for index,row in enumerate(frames[1:],1):
        assert abs(row['time']-index*dt)<1e-12;u,v,a,p=solid(row);ou,ov,oa,op=solid(last);c0=circ(last);c1=circ(row);report=row['report'];assert report is not None and report['vessel_energy'] is not None and 1<=report['pressure_evaluations']<=8 and report['completed_steps']>=report['network_steps']>0
        du=g*(u-ou);transfer=du+cc*(p-op);flow=transfer/dt;max_flow=max(max_flow,max(abs(q) for _,q in row['cells']))
        take('newmark_m',u-ou-dt*ov-.25*dt*dt*(oa+a));take('newmark_velocity',v-ov-.5*dt*(oa+a))
        take('pressure_residual_pa',R*flow-.5*((last['compartment_pressures'][1]-op)+(row['compartment_pressures'][1]-p)))
        take('source_balance_m3',c1-c0+transfer);take('inventory_m3',transfer+c1-c0)
        pwork=.5*(p+op)*du;solid_change=(.5*mass*v*v+.5*k*u*u)-(.5*mass*ov*ov+.5*k*ou*ou);fluid_change=.5*cc*(p*p-op*op);loss=R*flow*flow*dt
        interface=solid_change+fluid_change+report['network_source_work']+loss
        take('interface_energy_j',interface);take('wall_work_difference_j',solid_change-pwork)
        for key,value in [('transfer',transfer),('mean_flow',flow),('wall_delta',du),('pressure_work',pwork),('solid_energy_delta',solid_change),('chamber_energy_delta',fluid_change),('resistor_loss',loss),('initial_network_volume',c0),('final_network_volume',c1),('initial_compartment_pressure',last['compartment_pressures'][1]),('final_compartment_pressure',row['compartment_pressures'][1]),('pressure_residual',R*flow-.5*((last['compartment_pressures'][1]-op)+(row['compartment_pressures'][1]-p))),('interface_residual',interface)]:take('reported_arithmetic',report[key]-value)
        assert abs(report['pressure_residual'])<=1e-8 and abs(report['source_residual'])<=1e-12 and abs(report['inventory_residual'])<=1e-12 and abs(report['interface_residual'])<=1e-9 and report['resistor_loss']>=0
        last=row
    assert abs(last['time']-.012)<1e-12 and max_flow>1e-12
    bounds={'pressure_residual_pa':1e-8,'source_balance_m3':1e-12,'inventory_m3':1e-12,'interface_energy_j':1e-9,'wall_work_difference_j':1e-12,'solid_equilibrium_n':1e-9,'newmark_m':1e-12,'newmark_velocity':1e-10,'compartment_pressure_pa':1e-10,'reported_arithmetic':1e-10}
    checks={key:maxima[key]<=value for key,value in bounds.items()}
    return {'maxima':maxima,'checks':checks,'bounds':bounds,'final_pressure_pa':last['cavity_pressure'],'final_displacement_m':last['displacement'][1][0],'final_cell_flow_max_m3_s':max_flow,'initial_circulation_volume_m3':circ0}

def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);cases={str(n):audit(root/f'case-{n}'/'case.json') for n in (6,12,24)};checks={f'{n}_{key}':bool(v) for n,c in cases.items() for key,v in c['checks'].items()}
    comparisons={}
    for n in (6,12):
        p=abs(cases[str(n)]['final_pressure_pa']-cases['24']['final_pressure_pa'])/.5;u=abs(cases[str(n)]['final_displacement_m']-cases['24']['final_displacement_m'])/1e-6
        comparisons[str(n)]={'normalized_pressure_difference':p,'normalized_displacement_difference':u};checks[f'{n}_pressure_refinement']=bool(p<=.05);checks[f'{n}_displacement_refinement']=bool(u<=.05)
    result={'schema':'inertial-network-audit-v1','status':'passed' if all(checks.values()) else 'failed','checks':checks,'cases':cases,'same_solver_refinement':comparisons,'limitations':'Recorded network source work is trusted; the 1D trajectory is not independently re-solved. Synthetic lumped fluid, 1D vessel and solid only; no 3D fluid momentum, full network energy proof or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True);return 0 if result['status']=='passed' else 1
if __name__=='__main__':raise SystemExit(main())
