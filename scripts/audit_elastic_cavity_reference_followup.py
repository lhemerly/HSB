#!/usr/bin/env python3
"""Independently audit linear reference equations and saved comparisons."""
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys

import numpy as np

REPORT=Path('docs/evidence/elastic-cavity-reference-timestep-followup.json')
AUDIT=Path('docs/evidence/elastic-cavity-reference-timestep-followup-audit.json')
SCRIPT=Path('scripts/reference_elastic_cavity_timestep_followup.py')
PLAN=Path('docs/elastic-cavity-reference-timestep-followup-plan.md')
ARCHIVE=Path('data/elastic-cavity-vessel-refinement-v1/trajectory.json')


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def load_ref():
    spec=importlib.util.spec_from_file_location('independent_reference',SCRIPT)
    module=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def scalar_rhs(y,n):
    area=9e-6; stiffness=100.; rho=1060.; mu=.004; length=.01
    cap=2*area/stiffness; inertance=rho/area
    z=math.sqrt(inertance/cap); dx=length/n
    p0,p1,pc=y[:3]
    pressure=y[3:3+n]; inner=y[3+n:]
    flow=[(p0-pressure[0]+z*inner[0])/(1e6+z)]
    flow.extend(inner)
    flow.append((pressure[-1]+z*inner[-1]-p1)/(1e6+z))
    circuit=(p1-p0)/5e6; wall=(p1-pc)/5e6
    cw=1.3*.4/(1e6*.7)
    out=[(circuit-flow[0])/3.5e-7,(-circuit+flow[-1]-wall)/7.5e-7,wall/cw]
    out.extend((flow[j]-flow[j+1])/(cap*dx) for j in range(n))
    drag=8*math.pi*mu/(rho*area)
    out.extend(-(pressure[j]-pressure[j-1])/(inertance*dx)-drag*inner[j-1] for j in range(1,n))
    return out


def main():
    report=json.loads(REPORT.read_text()); archive=json.loads(ARCHIVE.read_text()); ref=load_ref()
    n=8; y=np.array([.11,-.17,.22]+[.07*(j-3) for j in range(n)]+[1e-8*(j-3) for j in range(n-1)])
    actual=ref.derivative(y,n); expected=scalar_rhs(y.tolist(),n)
    common_equilibrium=[.1]*(3+n)+[0.]*(n-1)
    equilibrium_error=max(abs(value) for value in scalar_rhs(common_equilibrium,n))
    pressure_difference=max(abs(float(a)-b) for a,b in zip(actual[:3+n],expected[:3+n],strict=True))
    flow_difference=max(abs(float(a)-b) for a,b in zip(actual[3+n:],expected[3+n:],strict=True))
    weighted=3.5e-7*expected[0]+7.5e-7*expected[1]+(1.3*.4/(1e6*.7))*expected[2]+(2*9e-6/100)*(.01/n)*sum(expected[3:3+n])
    source_checks=json.loads(Path('docs/evidence/elastic-cavity-vessel-refinement-checks.json').read_text())
    integrity=(sha(SCRIPT)==report['script_sha256'] and sha(PLAN)==report['plan_sha256'] and
        sha(ARCHIVE)==report['archived_trajectory_sha256'] and
        sha('docs/evidence/elastic-cavity-vessel-refinement.json')==report['archived_audit_sha256'] and
        sha('docs/evidence/elastic-cavity-vessel-refinement-checks.json')==report['archived_checks_sha256'] and
        all(sha(path)==digest for path,digest in source_checks['selected_source_sha256'].items()))
    equations=(pressure_difference<1e-10 and flow_difference<1e-16 and abs(weighted)<1e-18
               and equilibrium_error<1e-15)
    saved=report['reference_runs']
    grid=[]
    for coarse,fine in zip(saved,saved[1:]):
        p=max(abs(x-y)/.5 for a,b in zip(coarse['samples'],fine['samples'],strict=True)
              for x,y in zip(a['pressure_pa'],b['pressure_pa'],strict=True))
        q=max(abs(a['midpoint_flow_m3_s']-b['midpoint_flow_m3_s'])/1e-7
              for a,b in zip(coarse['samples'],fine['samples'],strict=True))
        grid.append((p,q))
    half=report['finest_half_timestep']
    fine=saved[-1]
    time_p=max(abs(x-y)/.5 for a,b in zip(fine['samples'],half['samples'],strict=True)
               for x,y in zip(a['pressure_pa'],b['pressure_pa'],strict=True))
    time_q=max(abs(a['midpoint_flow_m3_s']-b['midpoint_flow_m3_s'])/1e-7
               for a,b in zip(fine['samples'],half['samples'],strict=True))
    ref_checks=(report['reference_passed'] and all(report['reference_gates'].values()) and
        [run['cells'] for run in saved]==[256,512,1024,2048] and
        grid[-1][0]<.002 and grid[-1][1]<.002 and
        grid[-1][0]<=grid[-2][0] and grid[-1][1]<=grid[-2][1] and
        time_p<1e-5 and time_q<1e-5 and
        abs(time_p-report['finest_timestep_difference']['pressure'])<1e-14 and
        abs(time_q-report['finest_timestep_difference']['midpoint_flow'])<1e-14 and
        all(run['maximum_sampled_storage_drift_m3']<1e-12 for run in [*saved,half]) and
        all(abs(p-d['pressure'])<1e-14 and abs(q-d['midpoint_flow'])<1e-14
            for (p,q),d in zip(grid,report['successive_grid_differences'],strict=True)))
    reference=saved[-1]['samples']; comparison=report['production_comparison']
    verified=[]
    if comparison is not None:
        for run,record in zip(archive['runs'],comparison,strict=True):
            errs_p=[];errs_q=[];c=run['cell_count']
            for phase,index,stored in zip(reference,(7,15,23,31),record['phases'],strict=True):
                state=run['records'][index]['state']; cells=state['cells']
                p=[state['cavity_pressure'],*state['compartment_pressures']]
                q=(cells[c//2-1]['flow']+cells[c//2]['flow'])/2
                errs_p.extend(abs(a-b)/.5 for a,b in zip(p,phase['pressure_pa'],strict=True))
                errs_q.append(abs(q-phase['midpoint_flow_m3_s'])/1e-7)
                if stored['simulated_pressure_pa']!=p or stored['reference_pressure_pa']!=phase['pressure_pa'] or stored['simulated_midpoint_flow_m3_s']!=q or stored['reference_midpoint_flow_m3_s']!=phase['midpoint_flow_m3_s']:
                    raise ValueError('saved phase comparison mismatch')
            verified.append({'cells':c,'pressure':max(errs_p),'midpoint_flow':max(errs_q)})
            if abs(max(errs_p)-record['maximum_normalized_pressure_error'])>1e-14 or abs(max(errs_q)-record['maximum_normalized_midpoint_flow_error'])>1e-14:
                raise ValueError('saved maximum mismatch')
    comparison_ok=(len(verified)==4 and report['production_comparison_passed'] and
        all(r['pressure']<.05 and r['midpoint_flow']<.05 for r in verified) and
        verified[-1]['pressure']<verified[0]['pressure'] and verified[-1]['midpoint_flow']<verified[0]['midpoint_flow'])
    failed_prior=not json.loads(Path('docs/evidence/elastic-cavity-characteristic-reference.json').read_text())['reference_passed']
    gates={'integrity':integrity,'independent_scalar_equations':equations,'reference_gates_and_grid_arithmetic':ref_checks,
           'archived_phase_comparison':comparison_ok,'previous_reference_failed':failed_prior}
    out={'schema':'hemo-elastic-cavity-reference-timestep-audit-v1','checks':gates,'passed':all(gates.values()),
         'reference_report_sha256':sha(REPORT),'audit_source_sha256':sha(__file__),
         'scalar_pressure_derivative_max_error':pressure_difference,'scalar_flow_derivative_max_error':flow_difference,
         'scalar_common_pressure_equilibrium_error':equilibrium_error,
         'scalar_total_volume_derivative_m3_s':weighted,'verified_comparison':verified}
    AUDIT.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n')
    print(json.dumps(out,indent=2))
    return 0 if out['passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
