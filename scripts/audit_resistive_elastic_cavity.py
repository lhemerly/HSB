#!/usr/bin/env python3
"""Audit complete synthetic cavity histories against independent RC equations."""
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
    command=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example','resistive_elastic_cavity_fixture']
    start=time.monotonic()
    process=subprocess.run(command,check=True,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    elapsed=time.monotonic()-start
    args.trajectory.parent.mkdir(parents=True,exist_ok=True)
    args.trajectory.write_text(process.stdout)
    data=json.loads(process.stdout)
    if (data['young'],data['poisson'],data['resistance'],data['upstream_pressure'],data['duration'])!=(1e6,.3,1e5,100.,.2):
        raise ValueError('fixture model configuration')
    e,nu,resistance,source=(data[k] for k in ('young','poisson','resistance','upstream_pressure'))
    compliance=(1+nu)*(1-2*nu)/(e*(1-nu))
    tau=resistance*compliance
    analytic=source+(20.-source)*math.exp(-data['duration']/tau)
    limits=[.026,.013,.0066]
    cases=[]
    for run,dt,count,limit in zip(data['runs'],[.02,.01,.005],[10,20,40],limits,strict=True):
        if run['dt']!=dt or len(run['history'])!=count or run['initial']['pressure']!=20.:
            raise ValueError('fixture run schedule')
        prev=run['initial']; reference=20.; max_recurrence=max_volume=max_energy=max_scalar=max_gcl=0.
        totals={'source':0.,'heat':0.,'numerical':0.}
        for i,row in enumerate(run['history'],1):
            if any(not math.isfinite(float(v)) for v in row.values()):
                raise ValueError('nonfinite history value')
            reference=(reference+(dt/tau)*source)/(1+dt/tau)
            p=row['pressure']; q=(source-p)/resistance; dv=row['volume']-prev['volume']
            expected_energy=.5*compliance*p*p
            old_energy=.5*compliance*prev['pressure']**2
            volume_errors=[abs(row['time']-i*dt),abs(row['inflow']-q),abs(row['resistor_volume']-q*dt),
                           abs(row['volume_change']-dv),abs(row['volume_residual']-(dv-q*dt)),
                           abs(row['wall_volume']-dv),abs(row['inlet_outward_volume']+row['wall_volume']),
                           abs(row['wall_resistor_residual']-(row['wall_volume']-q*dt)),
                           abs(row['volume']-(1+compliance*p))]
            work=source*q*dt; heat=resistance*q*q*dt; numeric=.5*(p-prev['pressure'])*dv
            energy_errors=[abs(row['energy']-expected_energy),abs(row['source_work']-work),abs(row['resistor_heat']-heat),
                           abs(row['energy_change']-(expected_energy-old_energy)),abs(row['numerical_dissipation']-numeric),
                           abs(row['energy_residual']-(work-heat-(expected_energy-old_energy)-numeric))]
            max_recurrence=max(max_recurrence,abs(p-reference));max_volume=max(max_volume,*volume_errors)
            max_energy=max(max_energy,*energy_errors,abs(row['energy_residual']))
            max_scalar=max(max_scalar,row['scalar_error']);max_gcl=max(max_gcl,row['cell_gcl'],row['physical_cell_balance'])
            if row['pressure_evaluations']<1 or row['pressure_evaluations']>64 or heat< -1e-12 or numeric< -1e-12:
                raise ValueError('invalid iteration count or dissipation')
            totals['source']+=work;totals['heat']+=heat;totals['numerical']+=numeric
            prev=row
        final_error=abs(prev['pressure']-analytic)/80.
        global_energy=totals['source']-totals['heat']-totals['numerical']-(.5*compliance*prev['pressure']**2-.5*compliance*20.**2)
        passed=(final_error<limit and max_recurrence<=1e-6 and max_volume<=1e-12 and max_energy<=1e-9 and
                max_scalar<=1e-9 and max_gcl<=1e-12 and abs(global_energy)<=1e-9)
        cases.append({'dt_s':dt,'steps':count,'final_pressure_pa':prev['pressure'],'analytic_pressure_pa':analytic,
                      'normalized_final_pressure_error':final_error,'maximum_recurrence_error_pa':max_recurrence,
                      'maximum_volume_and_time_check_error':max_volume,'maximum_energy_check_error_j':max_energy,
                      'maximum_uniform_scalar_error':max_scalar,'maximum_cell_geometry_or_flux_error':max_gcl,
                      'cumulative_energy_residual_j':global_energy,'cumulative_work_j':totals,'passed':passed})
    ratios=[cases[1]['normalized_final_pressure_error']/cases[0]['normalized_final_pressure_error'],
            cases[2]['normalized_final_pressure_error']/cases[1]['normalized_final_pressure_error']]
    report={'schema':'hemo-resistive-elastic-cavity-audit-v1','command':command,'trajectory':str(args.trajectory),
            'trajectory_sha256':sha(args.trajectory),'script_sha256':sha(__file__),
            'fixture_source_sha256':sha('crates/hemo-coupling/examples/resistive_elastic_cavity_fixture.rs'),
            'process_wall_s_including_cargo':elapsed,'child_max_rss_kib_including_cargo':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            'analytical_time_constant_s':tau,'cases':cases,'refinement_ratios':ratios,
            'passed':all(c['passed'] for c in cases) and all(r<.55 for r in ratios),
            'scope':'synthetic lumped resistor and quasi-static solid; no fluid momentum or dynamic FSI'}
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if report['passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
