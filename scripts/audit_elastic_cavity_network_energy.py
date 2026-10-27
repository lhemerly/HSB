#!/usr/bin/env python3
"""Audit approximate synthetic cavity/0D/1D continuum energy from endpoints."""
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import time

ROOT=Path('data/elastic-cavity-network-energy-v1')
REPORT=Path('docs/evidence/elastic-cavity-network-energy.json')
TRAJECTORY=ROOT/'trajectory.json'
COMMAND=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling',
         '--features','elastic-cavity','--example','elastic_cavity_network_energy']
CASES=[(.005,16),(.0025,32),(.00125,64),(.000625,128)]
A0=9e-6; K=100.; PREF=.3; RHO=1060.; MU=.004; LENGTH=.01; RP=1e6; R=5e6
CW=(1+.3)*(1-2*.3)/(1e6*(1-.3)); CAP=[3.5e-7,7.5e-7]


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def vessel_energy(area,flow):
    x=math.sqrt(area/A0)-1
    elastic=A0*(PREF*(2*x+x*x)+K*(x*x+2*x*x*x/3))
    kinetic=RHO*flow*flow/(2*area)
    return elastic,kinetic


def measure(state):
    cells=state['cells'];ports=state['ports'];pressure=state['compartment_pressures']
    if len(cells)!=128 or len(ports)!=2 or len(pressure)!=2:
        raise ValueError('unexpected state shape')
    values=[state['time'],state['network_time'],state['cavity_pressure'],state['cavity_volume'],
        state['combined_volume'],state['vessel_volume'],state['circulation_volume'],
        *state['compartment_volumes'],*pressure,
        *(v for c in cells for v in (c['area'],c['flow'])),
        *(v for p in ports for v in (p['vessel_pressure'],p['compartment_pressure'],p['outward_flow']))]
    if not all(math.isfinite(v) for v in values) or any(c['area']<=0 for c in cells):
        raise ValueError('nonfinite or nonpositive state')
    if ({p['compartment'] for p in ports}!={0,1} or {p['node'] for p in ports}!={0,1}
        or any(p['blocked'] for p in ports)):
        raise ValueError('invalid ports')
    dx=LENGTH/len(cells)
    elastic=kinetic=viscous=0.
    for c in cells:
        e,k=vessel_energy(c['area'],c['flow'])
        elastic+=dx*e;kinetic+=dx*k
        viscous+=dx*8*math.pi*MU*c['flow']**2/c['area']**2
    comp=.5*sum(cap*p*p for cap,p in zip(CAP,pressure,strict=True))
    wall=.5*CW*state['cavity_pressure']**2
    direct=(pressure[0]-pressure[1])**2/R
    cavity=(pressure[1]-state['cavity_pressure'])**2/R
    port_diss=advective=port_error=port_pressure_error=0.
    for port in ports:
        pp=port['vessel_pressure'];q=port['outward_flow'];target=pressure[port['compartment']]
        root=1+(pp-PREF)/K
        if root<=0: raise ValueError('invalid port area')
        area=A0*root*root
        port_diss+=RP*q*q
        advective+=.5*RHO*q**3/area**2
        port_error=max(port_error,abs(q-(pp-target)/RP))
        port_pressure_error=max(port_pressure_error,abs(port['compartment_pressure']-target))
    volume=sum(c['area'] for c in cells)*dx+sum(state['compartment_volumes'])+state['cavity_volume']
    circuit=sum(state['compartment_volumes'])+sum(c['area'] for c in cells)*dx
    pcheck=max(abs(p-(v-1e-4)/cap) for p,v,cap in zip(pressure,state['compartment_volumes'],CAP,strict=True))
    return {'energy':{'wall':wall,'compartment':comp,'vessel_elastic':elastic,'vessel_kinetic':kinetic},
        'power':{'direct_resistor':direct,'cavity_resistor':cavity,'port_resistors':port_diss,
                 'viscous':viscous,'port_kinetic_outflow':advective},
        'volume_error':max(abs(state['combined_volume']-volume),abs(state['circulation_volume']-circuit),
                           abs(state['vessel_volume']-sum(c['area'] for c in cells)*dx),
                           abs(state['cavity_volume']-(1+CW*state['cavity_pressure']))),
        'pressure_error':max(pcheck,port_pressure_error),'port_error':port_error}


def audit(data):
    if (data['duration'],data['inner_step'],data['resistance'],data['tube_length'],data['unstressed_volume'],
        data['compliances'],data['young'],data['poisson']) != (.08,.000125,5e6,.01,1e-4,CAP,1e6,.3):
        raise ValueError('fixed fixture configuration')
    if len(data['runs'])!=4: raise ValueError('unexpected run count')
    results=[]
    for run,(dt,count) in zip(data['runs'],CASES,strict=True):
        if run['outer_step']!=dt or run['expected_count']!=count: raise ValueError('schedule mismatch')
        problems=[]
        if run['failure'] is not None or len(run['records'])!=count:
            problems.append({'failure':run['failure'],'completed_steps':len(run['records'])})
        prev=run['initial'];pm=measure(prev);energy0=sum(pm['energy'].values());initial_volume=prev['combined_volume']
        integrals={name:0. for name in pm['power']};wall_heat=wall_numerical=0.
        max_volume=pm['volume_error'];max_pressure=pm['pressure_error'];max_port=pm['port_error'];max_clock=0.;max_wall=0.
        if (abs(prev['time'])>1e-12 or abs(prev['cavity_pressure']-.1)>1e-9 or
            any(abs(a-b)>1e-9 for a,b in zip(prev['compartment_pressures'],[.069,.531],strict=True)) or
            any(abs(c['area']-A0)>1e-15 or c['flow']!=0 for c in prev['cells'])):
            problems.append({'reason':'initial state mismatch'})
        if energy0<=0: problems.append({'reason':'initial energy nonpositive'})
        for index,entry in enumerate(run['records'],1):
            state,report=entry['state'],entry['report']; current=measure(state)
            if not all(math.isfinite(v) for v in report.values()): raise ValueError('nonfinite report')
            if any(v<0 for name,v in current['power'].items() if name!='port_kinetic_outflow'):
                problems.append({'reason':'negative dissipative power','step':index})
            for name in integrals:
                integrals[name]+=.5*dt*(pm['power'][name]+current['power'][name])
            dv=state['cavity_volume']-prev['cavity_volume']; pc=state['cavity_pressure']; pprev=prev['cavity_pressure']
            dp=state['compartment_pressures'][1]-pc
            q=dp/R
            predicted_wall_change=.5*CW*(pc*pc-pprev*pprev)
            max_wall=max(max_wall,abs(report['wall_energy_change']-predicted_wall_change),
                abs(report['wall_numerical']-.5*(pc-pprev)*dv),
                abs(report['wall_resistor_dissipation']-R*q*q*dt),
                abs(report['wall_source_work']-state['compartment_pressures'][1]*q*dt),
                abs(report['wall_energy_residual']-(report['wall_source_work']-report['wall_resistor_dissipation']-report['wall_energy_change']-report['wall_numerical'])))
            wall_heat+=report['wall_resistor_dissipation'];wall_numerical+=report['wall_numerical']
            max_volume=max(max_volume,current['volume_error'],abs(state['combined_volume']-initial_volume),
                abs(report['source_volume']+dv),abs(report['volume_residual']),abs(report['network_balance']))
            max_pressure=max(max_pressure,current['pressure_error'],abs(report['source_pressure']-state['compartment_pressures'][1]))
            max_port=max(max_port,current['port_error'])
            max_clock=max(max_clock,abs(state['time']-index*dt),abs(state['time']-state['network_time']),abs(report['dt']-dt))
            prev,pm=state,current
        end=sum(pm['energy'].values());residual=end-energy0+sum(integrals.values());norm=residual/energy0 if energy0>0 else None
        if not (max_volume<1e-12 and max_pressure<1e-9 and max_port<1e-11 and max_clock<1e-12 and max_wall<1e-15):
            problems.append({'reason':'volume, pressure, port, clock or wall ledger check'})
        if not (end<energy0 and norm is not None and abs(norm)<.01):
            problems.append({'reason':'energy decrease or 0.01 residual gate'})
        results.append({'outer_step_s':dt,'completed_steps':len(run['records']),'initial_energy_j':energy0,
            'final_energy_j':end,'final_components_j':pm['energy'],'integrated_endpoint_powers_j':integrals,
            'exact_cavity_resistor_dissipation_j':wall_heat,'exact_wall_backward_euler_dissipation_j':wall_numerical,
            'unresolved_residual_j':residual,'normalized_unresolved_residual':norm,
            'residual_divided_by_stored_energy_loss':residual/(energy0-end) if energy0>end else None,
            'maximum_volume_error_m3':max_volume,'maximum_pressure_error_pa':max_pressure,
            'maximum_port_error_m3_s':max_port,'maximum_clock_error_s':max_clock,'maximum_wall_ledger_error_j':max_wall,
            'problems':problems,'passed':not problems})
    trend=(results[-1]['normalized_unresolved_residual'] is not None and results[0]['normalized_unresolved_residual'] is not None
           and abs(results[-1]['normalized_unresolved_residual'])<abs(results[0]['normalized_unresolved_residual']))
    return {'runs':results,'finest_residual_smaller_than_coarsest':trend,'passed':all(r['passed'] for r in results) and trend}


def main():
    ROOT.mkdir(parents=True,exist_ok=True);start=time.monotonic()
    process=subprocess.run(COMMAND,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False)
    (ROOT/'stderr.log').write_bytes(process.stderr);TRAJECTORY.write_bytes(process.stdout)
    report={'schema':'hemo-elastic-cavity-network-energy-v1','command':COMMAND,'exit_code':process.returncode,
        'trajectory_sha256':sha(TRAJECTORY),'plan_sha256':sha('docs/elastic-cavity-network-energy-plan.md'),
        'fixture_sha256':sha('crates/hemo-coupling/examples/elastic_cavity_network_energy.rs'),
        'script_sha256':sha(__file__),'process_wall_s_including_cargo':time.monotonic()-start,
        'child_max_rss_kib_including_cargo':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        'scope':'approximate endpoint quadrature, synthetic 0D/1D and quasi-static wall; not a complete discrete energy ledger'}
    try:
        if process.returncode: raise ValueError('fixture failed; inspect stderr')
        report.update(audit(json.loads(process.stdout)))
    except (ValueError,KeyError,TypeError,IndexError) as e:
        report.update({'passed':False,'audit_error':str(e)})
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if report['passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
