#!/usr/bin/env python3
"""Independent finer-grid and timestep comparison across a vessel wave transit."""
import json,math,sys
from pathlib import Path
import numpy as np
import reference_inertial_network_wavefront_laplace as ref

SCALE_P=.5;SCALE_Q=1e-7;SCALE_U=1e-6

def reference_checks(r):
    assert r['schema']=='inertial-network-wavefront-laplace-v1' and r['status']=='qualified' and all(r['checks'].values())
    runs=r['runs'];assert set(runs)=={'normal','fine','finer'}
    def diff(a,b):
        return {'pressure':max(abs(x-y)/SCALE_P for u,v in zip(a,b) for x,y in zip(u['pressures_pa'],v['pressures_pa'])),
                'port_flow':max(abs(x-y)/SCALE_Q for u,v in zip(a,b) for x,y in zip(u['outward_port_flows_m3_s'],v['outward_port_flows_m3_s'])),
                'wall_displacement':max(abs(u['wall_displacement_m']-v['wall_displacement_m'])/SCALE_U for u,v in zip(a,b)),
                'midpoint_flow':max(abs(u['midpoint_flow_m3_s']-v['midpoint_flow_m3_s'])/SCALE_Q for u,v in zip(a,b))}
    coarse=diff(runs['normal'],runs['fine']);fine=diff(runs['fine'],runs['finer']);assert all(fine[k]<=1e-5 and fine[k]<=coarse[k] for k in fine)
    assert max(r['function_errors'].values())<=1e-5 and max(r['storage_drift_m3'])<=1e-12
    for samples in runs.values():assert len(samples)==4 and all(abs(s['time_s']-t)<1e-12 for s,t in zip(samples,[.015,.030,.045,.060]))
    assert abs(runs['finer'][1]['midpoint_flow_m3_s']-runs['finer'][0]['midpoint_flow_m3_s'])>1e-12
    return {'coarse_difference':coarse,'fine_difference':fine,'maximum_function_error':max(r['function_errors'].values()),'maximum_storage_drift_m3':max(r['storage_drift_m3'])}

def case(path,n,reference,expected_step):
    r=json.loads(path.read_text());assert r['schema']=='inertial-network-wavefront-fine-fixture-v1' and r['steps']==24 and r['vessel_cells']==n and abs(r['dt']-.0025)<1e-15
    assert r['compliances']==[3.5e-7,7.5e-7] and r['unstressed_volumes']==[1e-4,1e-4] and r['vessel_length']==.01 and r['network_maximum_step']==expected_step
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
    root=Path(sys.argv[1]);out=Path(sys.argv[2]);reference=json.loads((root/'reference.json').read_text());refcheck=reference_checks(reference);samples=reference['runs']['finer'];refaudit=json.loads((root/'reference-audit.json').read_text());assert refaudit['status']=='passed'
    previous=json.loads((root/'previous-comparison.json').read_text());assert previous['scientific_status']=='failed' and not previous['checks']['fine_port_difference'] and not previous['checks']['fine_midpoint_difference']
    control=case(root/'control-128/case.json',128,samples,.000125);cases=[case(root/f'fine-{n}/case.json',n,samples,.000025) for n in (128,256,512)]
    old=json.loads((root/'previous-128.json').read_text());replayed=json.loads((root/'control-128/case.json').read_text());exact=old['history']==replayed['history'];assert exact
    def differences(a,b,key):return max(abs(u[key]-v[key])/SCALE_Q for u,v in zip(a['observed'],b['observed']))
    def port_difference(a,b):return max(abs(x-y)/SCALE_Q for u,v in zip(a['observed'],b['observed']) for x,y in zip(u['outward_port_flows_m3_s'],v['outward_port_flows_m3_s']))
    ports=[port_difference(a,b) for a,b in zip(cases,cases[1:])];midpoints=[differences(a,b,'midpoint_flow_m3_s') for a,b in zip(cases,cases[1:])]
    timed={'port':port_difference(control,cases[0]),'midpoint':differences(control,cases[0],'midpoint_flow_m3_s')}
    checks={'previous_scientific_failure_retained':True,'prior_control_exact':exact,'reference_qualified':True,
        'pressure_accuracy':all(c['maximum_pressure_error']<=.05 for c in cases),'port_accuracy':all(c['maximum_port_flow_error']<=.05 for c in cases),'midpoint_accuracy':all(c['maximum_midpoint_flow_error']<=.05 for c in cases),'wall_accuracy':all(c['maximum_wall_displacement_error']<=.05 for c in cases),
        'port_error_refines':all(a['maximum_port_flow_error']>b['maximum_port_flow_error'] for a,b in zip(cases,cases[1:])),
        'midpoint_error_refines':all(a['maximum_midpoint_flow_error']>b['maximum_midpoint_flow_error'] for a,b in zip(cases,cases[1:])),
        'port_spatial_sensitivity':max(ports)<=.01 and ports[-1]<=ports[0],
        'midpoint_spatial_sensitivity':max(midpoints)<=.01 and midpoints[-1]<=midpoints[0],
        'port_timestep_sensitivity':timed['port']<=.01,'midpoint_timestep_sensitivity':timed['midpoint']<=.01,
        'pressure_residual':all(c['maximum_pressure_residual_pa']<=1e-8 for c in cases+[control]),'source_balance':all(c['maximum_source_residual_m3']<=1e-12 for c in cases+[control]),'inventory':all(c['maximum_inventory_residual_m3']<=1e-12 for c in cases+[control]),'interface_energy':all(c['maximum_interface_energy_residual_j']<=1e-9 for c in cases+[control]),
        'midpoint_transition':all(abs(c['observed'][1]['midpoint_flow_m3_s']-c['observed'][0]['midpoint_flow_m3_s'])>1e-12 for c in cases)}
    result={'schema':'inertial-network-wavefront-fine-audit-v1','audit_integrity':'passed','scientific_status':'passed' if all(checks.values()) else 'failed','checks':checks,'reference_checks':refcheck,'cases':cases,'control':control,'port_spatial_differences':ports,'midpoint_spatial_differences':midpoints,'timestep_differences':timed,'limitations':'Previously observed synthetic case; linearized reference and recorded source work are not a nonlinear vessel re-integration, full energy proof, anatomical or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'scientific_status':result['scientific_status'],'checks':checks,'errors':[{k:c[k] for k in ('cells','maximum_pressure_error','maximum_port_flow_error','maximum_wall_displacement_error','maximum_midpoint_flow_error')} for c in cases],'port_differences':ports,'midpoint_differences':midpoints,'timestep':timed}),flush=True);return 0
if __name__=='__main__':raise SystemExit(main())
