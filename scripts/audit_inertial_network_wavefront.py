#!/usr/bin/env python3
"""Independent phase comparisons across a complete vessel wave transit."""
import json,math,sys
from pathlib import Path
import numpy as np
import reference_inertial_network_wavefront as ref

SCALE_P=.5;SCALE_Q=1e-7;SCALE_U=1e-6

def reference_checks(r):
    assert r['schema']=='inertial-network-wavefront-reference-v1' and r['status']=='qualified'
    runs=r['runs'];half=r['half_step'];assert [x['cells'] for x in runs]==[256,512,1024,2048] and half['cells']==2048
    def diff(a,b):
        return {'pressure':max(abs(x-y)/SCALE_P for u,v in zip(a['samples'],b['samples']) for x,y in zip(u['pressures_pa'],v['pressures_pa'])),
                'port_flow':max(abs(x-y)/SCALE_Q for u,v in zip(a['samples'],b['samples']) for x,y in zip(u['outward_port_flows_m3_s'],v['outward_port_flows_m3_s'])),
                'wall_displacement':max(abs(u['wall_displacement_m']-v['wall_displacement_m'])/SCALE_U for u,v in zip(a['samples'],b['samples'])),
                'midpoint_flow':max(abs(u['midpoint_flow_m3_s']-v['midpoint_flow_m3_s'])/SCALE_Q for u,v in zip(a['samples'],b['samples']))}
    ds=[diff(a,b) for a,b in zip(runs,runs[1:])];timed=diff(runs[-1],half)
    assert all(ds[-1][k]<=.002 and ds[-1][k]<=ds[-2][k] and timed[k]<=1e-5 for k in ds[-1]);assert max(x['storage_drift_m3'] for x in runs+[half])<=1e-12
    for case in runs+[half]:
        assert len(case['samples'])==4 and all(abs(s['time_s']-t)<1e-12 for s,t in zip(case['samples'],[.015,.030,.045,.060]))
    # Scalar independent construction of every ODE derivative on a small,
    # nonuniform state catches indexing, sign and storage mistakes.
    n=8;y=np.array([.09,.48,.12,-2e-8,3e-6]+[.3+(i-4)*.001 for i in range(n)]+[(i-3)*1e-9 for i in range(n-1)],float)
    dx=.01/n;cl=2*9e-6/100;inertance=1060/9e-6;drag=8*math.pi*.004/(1060*9e-6);g=-1/6;E=1e6;nu=.3;k=(E*nu/((1+nu)*(1-2*nu))+2*E/(2*(1+nu)))/6;m=1000/24
    p0,p1,pc,u,v=y[:5];p=y[5:5+n];q=y[5+n:];edges=[(p0-p[0])/1e6]+list(q)+[(p[-1]-p1)/1e6]
    independent=[((p1-p0)/5e6-edges[0])/3.5e-7,((p0-p1)/5e6+edges[-1]-(p1-pc)/5e6)/7.5e-7,((p1-pc)/5e6-g*v)/1e-6,v,(g*pc-k*u)/m]
    independent.extend((edges[i]-edges[i+1])/(cl*dx) for i in range(n));independent.extend(-(p[i+1]-p[i])/(inertance*dx)-drag*q[i] for i in range(n-1))
    got=ref.rhs(y,n);assert np.max(abs(got-np.array(independent)))<1e-12
    rate=3.5e-7*independent[0]+7.5e-7*independent[1]+1e-6*independent[2]+g*independent[3]+cl*dx*sum(independent[5:5+n]);assert abs(rate)<1e-18
    return {'spatial_differences':ds,'time_difference':timed,'independent_derivative_max_error':float(np.max(abs(got-np.array(independent)))),'independent_storage_rate_m3_s':abs(rate)}

def case(path,n,reference):
    r=json.loads(path.read_text());assert r['schema']=='inertial-network-wavefront-fixture-v1' and r['steps']==24 and r['vessel_cells']==n and abs(r['dt']-.0025)<1e-15
    assert r['compliances']==[3.5e-7,7.5e-7] and r['unstressed_volumes']==[1e-4,1e-4] and r['vessel_length']==.01 and r['network_maximum_step']==.000125
    rows=r['history'];assert len(rows)==25;g=-1/6;cc=1e-6;R=5e6;dt=.0025;E=1e6;nu=.3;k=(E*nu/((1+nu)*(1-2*nu))+2*E/(2*(1+nu)))/6;m=1000/24
    observed=[];max_flow=0.;max_inventory=0.;max_source=0.;max_energy=0.;max_residual=0.
    def volume(row):
        assert len(row['cells'])==n and len(row['compartment_volumes'])==2 and all(x[0]>0 and all(math.isfinite(a) for a in x) for x in row['cells'])
        for vol,p,c in zip(row['compartment_volumes'],row['compartment_pressures'],r['compliances']):assert vol>0 and abs(p-(vol-1e-4)/c)<1e-10
        return sum(row['compartment_volumes'])+.01/n*sum(x[0] for x in row['cells'])
    assert abs(rows[0]['cavity_pressure']-.1)<1e-14 and abs(rows[0]['compartment_pressures'][0]-.069)<1e-12 and abs(rows[0]['compartment_pressures'][1]-.531)<1e-12
    prev=rows[0];volume(prev)
    for i,row in enumerate(rows[1:],1):
        assert abs(row['time']-i*dt)<1e-12;report=row['report'];assert report is not None and report['vessel_energy'] is not None
        u=row['displacement'][1][0];u0=prev['displacement'][1][0];v=row['velocity'][1][0];v0=prev['velocity'][1][0];a=row['acceleration'][1][0];a0=prev['acceleration'][1][0];p=row['cavity_pressure'];p0=prev['cavity_pressure'];
        assert abs(m*a+k*u-g*p)<1e-9 and abs(u-u0-dt*v0-.25*dt*dt*(a0+a))<1e-12 and abs(v-v0-.5*dt*(a0+a))<1e-10
        delta=g*(u-u0);transfer=delta+cc*(p-p0);flow=transfer/dt;vol0=volume(prev);vol1=volume(row)
        residual=R*flow-.5*((prev['compartment_pressures'][1]-p0)+(row['compartment_pressures'][1]-p));source=vol1-vol0+transfer;inventory=transfer+vol1-vol0
        solid=(.5*m*v*v+.5*k*u*u)-(.5*m*v0*v0+.5*k*u0*u0);fluid=.5*cc*(p*p-p0*p0);loss=R*flow*flow*dt;work=.5*(p+p0)*delta;energy=solid+fluid+report['network_source_work']+loss
        assert abs(solid-work)<1e-12 and abs(report['transfer']-transfer)<1e-12 and abs(report['mean_flow']-flow)<1e-12 and abs(report['pressure_residual']-residual)<1e-10 and abs(report['interface_residual']-energy)<1e-12
        max_residual=max(max_residual,abs(residual));max_source=max(max_source,abs(source));max_inventory=max(max_inventory,abs(inventory));max_energy=max(max_energy,abs(energy));max_flow=max(max_flow,max(abs(c[1]) for c in row['cells']))
        assert report['vessel_energy'] is not None and report['completed_steps']>=report['network_steps']>0 and report['completed_attempts']>=report['network_attempts']
        ports=sorted(report['endpoint_ports'],key=lambda x:x['node']);assert len(ports)==2 and [x['node'] for x in ports]==[0,1]
        # The characteristic solver's configured root criterion is 1e-6 Pa.
        for index,x in enumerate(ports):assert not x['blocked'] and x['compartment']==index and abs(x['compartment_pressure']-row['compartment_pressures'][index])<1e-12 and abs(x['pressure']-x['compartment_pressure']-1e6*x['outward_flow'])<=1e-6
        if i in (6,12,18,24):observed.append({'time_s':row['time'],'pressures_pa':[p,*row['compartment_pressures']],'outward_port_flows_m3_s':[x['outward_flow'] for x in ports],'wall_displacement_m':u,'midpoint_flow_m3_s':0.5*(row['cells'][n//2-1][1]+row['cells'][n//2][1])})
        prev=row
    assert max_flow>1e-12
    phase=[]
    for x,y in zip(observed,reference):
        assert abs(x['time_s']-y['time_s'])<1e-12
        phase.append({'time_s':x['time_s'],'pressure_error':max(abs(a-b)/SCALE_P for a,b in zip(x['pressures_pa'],y['pressures_pa'])),'port_flow_error':max(abs(a-b)/SCALE_Q for a,b in zip(x['outward_port_flows_m3_s'],y['outward_port_flows_m3_s'])),'wall_displacement_error':abs(x['wall_displacement_m']-y['wall_displacement_m'])/SCALE_U,'midpoint_flow_error':abs(x['midpoint_flow_m3_s']-y['midpoint_flow_m3_s'])/SCALE_Q})
    return {'cells':n,'phases':phase,'observed':observed,'maximum_pressure_error':max(x['pressure_error'] for x in phase),'maximum_port_flow_error':max(x['port_flow_error'] for x in phase),'maximum_wall_displacement_error':max(x['wall_displacement_error'] for x in phase),'maximum_midpoint_flow_error':max(x['midpoint_flow_error'] for x in phase),'maximum_pressure_residual_pa':max_residual,'maximum_source_residual_m3':max_source,'maximum_inventory_residual_m3':max_inventory,'maximum_interface_energy_residual_j':max_energy,'maximum_cell_flow_m3_s':max_flow}

def main():
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);reference=json.loads((root/'reference.json').read_text());refcheck=reference_checks(reference);samples=reference['runs'][-1]['samples']
    cases=[case(root/f'case-{n}'/'case.json',n,samples) for n in (16,32,64,128)]
    # The 16-cell reference starts from the prior saved initial state.
    old=json.loads((root/'baseline-case.json').read_text());new=json.loads((root/'case-16/case.json').read_text());exact_prior=old['history'][0]==new['history'][0];assert exact_prior
    pair=[]
    for a,b in zip(cases,cases[1:]):
        diff=max(abs(x-y)/SCALE_Q for u,v in zip(a['observed'],b['observed']) for x,y in zip(u['outward_port_flows_m3_s'],v['outward_port_flows_m3_s']))
        pair.append(diff)
    midpoint_pair=[max(abs(u['midpoint_flow_m3_s']-v['midpoint_flow_m3_s'])/SCALE_Q for u,v in zip(a['observed'],b['observed'])) for a,b in zip(cases,cases[1:])]
    checks={'reference_qualified':True,'prior_initial_exact':exact_prior,
        'pressure_accuracy':all(c['maximum_pressure_error']<=.05 for c in cases),'flow_accuracy':all(c['maximum_port_flow_error']<=.05 for c in cases),'midpoint_accuracy':all(c['maximum_midpoint_flow_error']<=.05 for c in cases),'wall_accuracy':all(c['maximum_wall_displacement_error']<=.05 for c in cases),
        'flow_refines':all(a['maximum_port_flow_error']>b['maximum_port_flow_error'] for a,b in zip(cases,cases[1:])),
        'fine_port_difference':pair[-1]<=.01 and pair[-1]<=pair[-2], 'fine_midpoint_difference':midpoint_pair[-1]<=.01 and midpoint_pair[-1]<=midpoint_pair[-2],
        'midpoint_transition':all(abs(c['observed'][1]['midpoint_flow_m3_s']-c['observed'][0]['midpoint_flow_m3_s'])>1e-12 for c in cases),
        'pressure_residual':all(c['maximum_pressure_residual_pa']<=1e-8 for c in cases),'source_balance':all(c['maximum_source_residual_m3']<=1e-12 for c in cases),'inventory':all(c['maximum_inventory_residual_m3']<=1e-12 for c in cases),'interface_energy':all(c['maximum_interface_energy_residual_j']<=1e-9 for c in cases)}
    result={'schema':'inertial-network-wavefront-audit-v1','audit_integrity':'passed','scientific_status':'passed' if all(checks.values()) else 'failed','checks':checks,'reference_checks':refcheck,'cases':cases,'successive_port_differences':pair,'successive_midpoint_differences':midpoint_pair,'limitations':'Independent reference is linearized and approximate; accepted source-stage work and nonlinear vessel updates are not independently re-integrated. Synthetic CPU only, no clinical or anatomical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'scientific_status':result['scientific_status'],'checks':checks,'errors':[{k:c[k] for k in ('cells','maximum_pressure_error','maximum_port_flow_error','maximum_wall_displacement_error','maximum_midpoint_flow_error')} for c in cases],'pair':pair}),flush=True)
    return 0
if __name__=='__main__':raise SystemExit(main())
