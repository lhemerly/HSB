#!/usr/bin/env python3
"""Independently check the synthetic cavity/0D/1D trajectory ledgers."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import resource
import subprocess
import time


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--trajectory',type=Path,required=True)
    args=parser.parse_args()
    command=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example','elastic_cavity_circulation_fixture']
    started=time.monotonic()
    process=subprocess.run(command,check=True,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    elapsed=time.monotonic()-started
    args.trajectory.parent.mkdir(parents=True,exist_ok=True)
    args.trajectory.write_text(process.stdout)
    data=json.loads(process.stdout)
    fixed=(data['duration'],data['outer_step'],data['cavity_resistance'],data['port_resistance'],data['tube_length'],data['compartment_unstressed'],data['compartment_compliances'],data['wall_young'],data['wall_poisson'])
    if fixed!=(.012,.002,5e6,1e6,.01,1e-4,[3.5e-7,7.5e-7],1e6,.3):
        raise ValueError('fixture configuration')
    e,nu=data['wall_young'],data['wall_poisson']
    compliance=(1+nu)*(1-2*nu)/(e*(1-nu))
    runs=[]
    for run,substep in zip(data['runs'],[.0005,.00025,.000125],strict=True):
        if run['substep']!=substep or len(run['records'])!=6:
            raise ValueError('fixture schedule')
        prev=run['initial']; initial_total=prev['combined_volume']; phases=[]
        max_volume=max_pressure=max_port_flow=max_clock=max_gcl=max_scalar=max_flow=0.
        total_network_steps=total_network_attempts=0
        def check_snapshot(state):
            nonlocal max_volume,max_pressure,max_clock,max_flow
            if len(state['cells'])!=16 or len(state['compartment_volumes'])!=2 or len(state['compartment_pressures'])!=2:
                raise ValueError('state shape')
            if not all(math.isfinite(v) for cell in state['cells'] for v in cell.values()):
                raise ValueError('nonfinite vessel state')
            vessel=sum(cell['area'] for cell in state['cells'])*data['tube_length']/16.
            circuit=sum(state['compartment_volumes'])
            p=[(v-data['compartment_unstressed'])/c for v,c in zip(state['compartment_volumes'],data['compartment_compliances'],strict=True)]
            max_volume=max(max_volume,abs(state['vessel_volume']-vessel),abs(state['circulation_volume']-(vessel+circuit)),
                           abs(state['combined_volume']-(state['cavity_volume']+vessel+circuit)),abs(state['combined_volume']-initial_total),
                           abs(state['cavity_volume']-(1+compliance*state['cavity_pressure'])))
            max_pressure=max(max_pressure,*[abs(a-b) for a,b in zip(p,state['compartment_pressures'],strict=True)])
            max_clock=max(max_clock,abs(state['time']-state['network_time']))
            max_flow=max(max_flow,max(abs(cell['flow']) for cell in state['cells']))
        check_snapshot(prev)
        for i,entry in enumerate(run['records'],1):
            state,report=entry['state'],entry['report']
            check_snapshot(state)
            dt=report['dt']; pc=state['cavity_pressure']; ps=state['compartment_pressures'][1]
            q=(ps-pc)/data['cavity_resistance'];dv=state['cavity_volume']-prev['cavity_volume']
            dc=state['circulation_volume']-prev['circulation_volume']
            max_clock=max(max_clock,abs(dt-.002),abs(state['time']-i*.002))
            max_volume=max(max_volume,abs(report['inflow']-q)*dt,abs(report['resistor_volume']-q*dt),
                abs(report['cavity_volume_change']-dv),abs(report['volume_residual']-(dv-q*dt)),
                abs(report['source_volume']+dv),abs(report['source_residual']-(dc+dv)),
                abs(report['combined_error']-((state['combined_volume']-prev['combined_volume']))),
                abs(report['wall_resistor_residual']),abs(report['network_balance']))
            max_pressure=max(max_pressure,abs(report['source_pressure']-ps))
            bracket=report['pressure_bracket']; endpoints=report['bracket_endpoints']
            if bracket!=[0.,.5] or not bracket[0]<=pc<=bracket[1] or len(endpoints)!=2:
                raise ValueError('pressure bracket')
            for j,endpoint in enumerate(endpoints):
                if endpoint['pressure']!=bracket[j]:
                    raise ValueError('pressure endpoint')
                check=endpoint['volume']-prev['cavity_volume']-dt*(endpoint['source_pressure']-endpoint['pressure'])/data['cavity_resistance']
                max_volume=max(max_volume,abs(endpoint['residual']-check),abs(endpoint['volume']-(1+compliance*endpoint['pressure'])))
            if endpoints[0]['residual']>0. or endpoints[1]['residual']<0.:
                raise ValueError('unbracketed endpoint residuals')
            if not 2<=report['pressure_evaluations']<=64 or report['total_network_steps']<report['network_steps'] or report['total_network_attempts']<report['network_attempts']:
                raise ValueError('inconsistent work accounting')
            total_network_steps+=report['total_network_steps'];total_network_attempts+=report['total_network_attempts']
            for port in report['ports']:
                if port['blocked'] or port['compartment'] not in (0,1):
                    raise ValueError('unexpected port')
                expected=(port['vessel_pressure']-port['compartment_pressure'])/data['port_resistance']
                max_port_flow=max(max_port_flow,abs(port['outward_flow']-expected))
                max_pressure=max(max_pressure,abs(port['compartment_pressure']-state['compartment_pressures'][port['compartment']]))
            max_gcl=max(max_gcl,report['cell_gcl'],report['physical_cell_balance'])
            max_scalar=max(max_scalar,report['scalar_error'])
            if i in (1,2,4,6):
                phases.append([pc,*state['compartment_pressures']])
            prev=state
        passed=(max_volume<=1e-12 and max_pressure<=1e-9 and max_port_flow<=1e-11 and max_clock<=1e-12
                and max_gcl<=1e-12 and max_scalar<=1e-9 and max_flow>1e-12)
        runs.append({'substep_s':substep,'phases_pa':phases,'maximum_volume_ledger_error_m3':max_volume,
            'maximum_pressure_reconstruction_error_pa':max_pressure,'maximum_port_resistor_error_m3_s':max_port_flow,
            'maximum_clock_error_s':max_clock,'maximum_cell_geometry_or_flux_error':max_gcl,'maximum_uniform_scalar_error':max_scalar,
            'maximum_abs_vessel_cell_flow_m3_s':max_flow,'total_network_steps_across_searches':total_network_steps,
            'total_network_attempts_across_searches':total_network_attempts,'passed':passed})
    differences=[]
    for run in runs[:2]:
        differences.append(max(abs(a-b)/.5 for row,reference in zip(run['phases_pa'],runs[2]['phases_pa'],strict=True)
                               for a,b in zip(row,reference,strict=True)))
    report={'schema':'hemo-elastic-cavity-circulation-audit-v1','command':command,'trajectory':str(args.trajectory),
            'trajectory_sha256':sha(args.trajectory),'script_sha256':sha(__file__),
            'fixture_source_sha256':sha('crates/hemo-coupling/examples/elastic_cavity_circulation_fixture.rs'),
            'process_wall_s_including_cargo':elapsed,'child_max_rss_kib_including_cargo':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            'runs':runs,'normalized_phase_difference_from_finest':differences,
            'passed':all(run['passed'] for run in runs) and all(d<.05 for d in differences),
            'scope':'synthetic 0D/1D circulation and quasi-static wall; same-solver sensitivity is not independent accuracy'}
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if report['passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
