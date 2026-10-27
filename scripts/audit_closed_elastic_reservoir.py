#!/usr/bin/env python3
"""Independent closed two-compliance pressure, volume and energy audit."""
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
    command=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example','closed_elastic_reservoir_fixture']
    start=time.monotonic()
    process=subprocess.run(command,check=True,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    elapsed=time.monotonic()-start
    args.trajectory.parent.mkdir(parents=True,exist_ok=True)
    args.trajectory.write_text(process.stdout)
    data=json.loads(process.stdout)
    if (data['young'],data['poisson'],data['resistance'],data['reservoir_unstressed_volume'],data['duration'])!=(1e6,.3,1e5,1.,.2):
        raise ValueError('fixture configuration')
    e,nu,r,cu=(data[k] for k in ('young','poisson','resistance','reservoir_compliance'))
    cc=(1+nu)*(1-2*nu)/(e*(1-nu))
    if abs(cu-2*cc)>1e-18:
        raise ValueError('reservoir compliance')
    tau=r*cc*cu/(cc+cu);equilibrium=(cc*20.+cu*100.)/(cc+cu)
    exact=equilibrium+(20.-equilibrium)*math.exp(-.2/tau)
    cases=[]
    for run,dt,count,limit in zip(data['runs'],[.02,.01,.005],[10,20,40],[.011,.0053,.0026],strict=True):
        if run['dt']!=dt or len(run['history'])!=count:
            raise ValueError('run schedule')
        prev=run['initial']; difference=80.; max_pressure=max_volume=max_energy=max_gcl=max_scalar=0.
        total0=prev['cavity_volume']+prev['reservoir_volume']
        energy0=prev['cavity_energy']+prev['reservoir_energy']
        heat_sum=numeric_wall_sum=numeric_reservoir_sum=0.
        for i,row in enumerate(run['history'],1):
            if any(not math.isfinite(float(v)) for v in row.values()):
                raise ValueError('nonfinite history')
            difference/=1.+dt/tau
            reference_cavity=equilibrium-cu/(cc+cu)*difference
            reference_reservoir=equilibrium+cc/(cc+cu)*difference
            pc,pr=row['cavity_pressure'],row['reservoir_pressure']
            vc,vr=row['cavity_volume'],row['reservoir_volume']
            dv=vc-prev['cavity_volume'];q=(pr-pc)/r
            old_r_energy=.5*(prev['reservoir_volume']-1.)**2/cu
            new_r_energy=.5*(vr-1.)**2/cu
            wall_energy=.5*cc*pc*pc; old_wall_energy=.5*cc*prev['cavity_pressure']**2
            heat=r*q*q*dt;wall_numeric=.5*(pc-prev['cavity_pressure'])*dv;reservoir_numeric=.5*dv*dv/cu
            energy_residual=(wall_energy-old_wall_energy)+(new_r_energy-old_r_energy)+heat+wall_numeric+reservoir_numeric
            volume_errors=[abs(row['time']-i*dt),abs(row['inflow']-q),abs(row['resistor_volume']-q*dt),
                           abs(row['volume_change']-dv),abs(row['volume_residual']-(dv-q*dt)),
                           abs(vr-(prev['reservoir_volume']-dv)),abs(vc-(1+cc*pc)),abs(pr-(vr-1.)/cu),
                           abs(vc+vr-total0),abs(row['total_volume_error']),abs(row['wall_resistor_residual'])]
            energy_errors=[abs(row['cavity_energy']-wall_energy),abs(row['resistor_heat']-heat),
                           abs(row['wall_energy_change']-(wall_energy-old_wall_energy)),
                           abs(row['reservoir_energy_change']-(new_r_energy-old_r_energy)),
                           abs(row['wall_numerical']-wall_numeric),abs(row['reservoir_numerical']-reservoir_numeric),
                           abs(row['energy_residual']-energy_residual),abs(row['energy_residual'])]
            max_pressure=max(max_pressure,abs(pc-reference_cavity),abs(pr-reference_reservoir))
            max_volume=max(max_volume,*volume_errors);max_energy=max(max_energy,*energy_errors)
            max_gcl=max(max_gcl,row['cell_gcl'],row['physical_cell_balance']);max_scalar=max(max_scalar,row['scalar_error'])
            if row['pressure_evaluations']<1 or row['pressure_evaluations']>64 or heat< -1e-12 or wall_numeric< -1e-12 or reservoir_numeric<0:
                raise ValueError('invalid iterations or dissipation')
            heat_sum+=heat;numeric_wall_sum+=wall_numeric;numeric_reservoir_sum+=reservoir_numeric
            prev=row
        final_error=abs(prev['cavity_pressure']-exact)/80.
        final_energy=.5*cc*prev['cavity_pressure']**2+.5*(prev['reservoir_volume']-1.)**2/cu
        cumulative=final_energy-energy0+heat_sum+numeric_wall_sum+numeric_reservoir_sum
        passed=(final_error<limit and max_pressure<=1e-6 and max_volume<=1e-12 and max_energy<=1e-9
                and max_gcl<=1e-12 and max_scalar<=1e-9 and abs(cumulative)<=1e-9)
        cases.append({'dt_s':dt,'steps':count,'final_cavity_pressure_pa':prev['cavity_pressure'],'analytic_cavity_pressure_pa':exact,
                      'normalized_final_pressure_error':final_error,'maximum_pressure_recurrence_error_pa':max_pressure,
                      'maximum_volume_time_and_flux_check_error':max_volume,'maximum_energy_check_error_j':max_energy,
                      'maximum_cell_geometry_or_flux_error':max_gcl,'maximum_uniform_scalar_error':max_scalar,
                      'cumulative_energy_residual_j':cumulative,'cumulative_resistor_heat_j':heat_sum,
                      'cumulative_wall_numerical_j':numeric_wall_sum,'cumulative_reservoir_numerical_j':numeric_reservoir_sum,'passed':passed})
    ratios=[cases[1]['normalized_final_pressure_error']/cases[0]['normalized_final_pressure_error'],
            cases[2]['normalized_final_pressure_error']/cases[1]['normalized_final_pressure_error']]
    report={'schema':'hemo-closed-elastic-reservoir-audit-v1','command':command,'trajectory':str(args.trajectory),
            'trajectory_sha256':sha(args.trajectory),'script_sha256':sha(__file__),
            'fixture_source_sha256':sha('crates/hemo-coupling/examples/closed_elastic_reservoir_fixture.rs'),
            'process_wall_s_including_cargo':elapsed,'child_max_rss_kib_including_cargo':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
            'analytic_equilibrium_pressure_pa':equilibrium,'analytic_time_constant_s':tau,'cases':cases,'refinement_ratios':ratios,
            'passed':all(c['passed'] for c in cases) and all(x<.53 for x in ratios),
            'scope':'synthetic closed 0D reservoir and quasi-static solid; no 3D momentum or dynamic FSI'}
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if report['passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
