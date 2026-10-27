#!/usr/bin/env python3
"""Independent staggered linear circulation/cavity reference and frozen comparison."""
import hashlib
import json
import math
from pathlib import Path
import platform
import resource
import sys
import time

import numpy as np

ROOT=Path('data/elastic-cavity-reference-timestep-followup-v1')
REPORT=Path('docs/evidence/elastic-cavity-reference-timestep-followup.json')
ARCHIVE=Path('data/elastic-cavity-vessel-refinement-v1/trajectory.json')
ARCHIVE_AUDIT=Path('docs/evidence/elastic-cavity-vessel-refinement.json')
ARCHIVE_CHECKS=Path('docs/evidence/elastic-cavity-vessel-refinement-checks.json')
A0=9e-6
K=100.0
RHO=1060.0
MU=.004
L=.01
RP=1e6
R0=5e6
RW=5e6
C0=3.5e-7
C1=7.5e-7
CW=(1+.3)*(1-2*.3)/(1e6*(1-.3))
CL=2*A0/K
INERTANCE=RHO/A0
GAMMA=8*math.pi*MU/(RHO*A0)
WAVE_SPEED=1/math.sqrt(CL*INERTANCE)
IMPEDANCE=math.sqrt(INERTANCE/CL)
PRESSURE_SCALE=.5
FLOW_SCALE=1e-7


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def derivative(y,n):
    dx=L/n
    p0,p1,pw=y[:3]
    p=y[3:3+n]
    qi=y[3+n:]
    edges=np.empty(n+1,dtype=np.float64)
    edges[0]=(p0-p[0]+IMPEDANCE*qi[0])/(RP+IMPEDANCE)
    edges[1:n]=qi
    edges[n]=(p[-1]+IMPEDANCE*qi[-1]-p1)/(RP+IMPEDANCE)
    circuit=(p1-p0)/R0
    wall=(p1-pw)/RW
    d=np.empty_like(y)
    d[0]=(circuit-edges[0])/C0
    d[1]=(-circuit+edges[n]-wall)/C1
    d[2]=wall/CW
    d[3:3+n]=(edges[:-1]-edges[1:])/(CL*dx)
    d[3+n:]=-(p[1:]-p[:-1])/(INERTANCE*dx)-GAMMA*qi
    return d


def storage(y,n):
    return C0*y[0]+C1*y[1]+CW*y[2]+CL*(L/n)*np.sum(y[3:3+n])


def solve(n,divisor=1):
    hmax=.25*(L/n)/WAVE_SPEED
    per_phase=4*math.ceil((.02/hmax)/4)*divisor
    dt=.02/per_phase
    y=np.zeros(3+n+n-1,dtype=np.float64)
    y[:3]=[.069-.3,.531-.3,.1-.3]
    initial_storage=storage(y,n)
    drift=0.0
    samples=[]
    for k in range(1,4*per_phase+1):
        a=derivative(y,n)
        b=derivative(y+dt*a/2,n)
        c=derivative(y+dt*b/2,n)
        d=derivative(y+dt*c,n)
        y += (dt/6)*(a+2*b+2*c+d)
        if k%per_phase==0:
            if not np.isfinite(y).all():
                raise ValueError('nonfinite independent reference state')
            drift=max(drift,abs(storage(y,n)-initial_storage))
            samples.append({'time':.02*(k//per_phase),
                'pressure_pa':[float(y[2]+.3),float(y[0]+.3),float(y[1]+.3)],
                'midpoint_flow_m3_s':float(y[3+n+n//2-1])})
    return {'cells':n,'steps_per_phase':per_phase,'dt_s':dt,'samples':samples,
            'maximum_sampled_storage_drift_m3':drift}


def difference(a,b):
    return {'pressure':max(abs(x-y)/PRESSURE_SCALE for p,q in zip(a['samples'],b['samples'],strict=True)
                           for x,y in zip(p['pressure_pa'],q['pressure_pa'],strict=True)),
            'midpoint_flow':max(abs(p['midpoint_flow_m3_s']-q['midpoint_flow_m3_s'])/FLOW_SCALE
                                for p,q in zip(a['samples'],b['samples'],strict=True))}


def direct_comparison(run,reference):
    samples=[]
    count=run['cell_count']
    for index, ref in zip((7,15,23,31),reference['samples'],strict=True):
        state=run['records'][index]['state']
        if abs(state['time']-ref['time'])>1e-12:
            raise ValueError('archive physical time mismatch')
        cells=state['cells']
        if len(cells)!=count:
            raise ValueError('archive spatial shape mismatch')
        pressures=[state['cavity_pressure'],*state['compartment_pressures']]
        flow=(cells[count//2-1]['flow']+cells[count//2]['flow'])/2
        samples.append({'time':ref['time'],'simulated_pressure_pa':pressures,
                        'reference_pressure_pa':ref['pressure_pa'],'simulated_midpoint_flow_m3_s':flow,
                        'reference_midpoint_flow_m3_s':ref['midpoint_flow_m3_s']})
    errp=max(abs(a-b)/PRESSURE_SCALE for row in samples for a,b in zip(row['simulated_pressure_pa'],row['reference_pressure_pa'],strict=True))
    errq=max(abs(row['simulated_midpoint_flow_m3_s']-row['reference_midpoint_flow_m3_s'])/FLOW_SCALE for row in samples)
    return {'cells':count,'maximum_normalized_pressure_error':errp,'maximum_normalized_midpoint_flow_error':errq,'phases':samples}


def main():
    start=time.monotonic()
    ROOT.mkdir(parents=True,exist_ok=True)
    prior=json.loads(ARCHIVE_AUDIT.read_text())
    checks=json.loads(ARCHIVE_CHECKS.read_text())
    sources=checks['selected_source_sha256']
    archive_ok=(prior['passed'] and checks['all_checks_passed'] and sha(ARCHIVE)==prior['trajectory_sha256']
                and all(Path(path).is_file() and sha(path)==digest for path,digest in sources.items()))
    reference=[]
    for n in (256,512,1024,2048):
        reference.append(solve(n,4))
        print('reference cells',n,'complete',flush=True)
    half=solve(2048,8)
    diffs=[difference(a,b) for a,b in zip(reference,reference[1:])]
    timediff=difference(reference[-1],half)
    n=32
    fixed=np.full(3+n+n-1,.1,dtype=float)
    fixed[3+n:]=0.
    equilibrium=float(np.max(np.abs(derivative(fixed,n))))
    probe=np.linspace(-.2,.2,3+n+n-1,dtype=float)
    probe[3+n:]*=1e-7
    rate=abs(storage(derivative(probe,n),n))
    gates={'archive_provenance':archive_ok,
        'space_pressure':diffs[-1]['pressure']<.002 and diffs[-1]['pressure']<=diffs[-2]['pressure'],
        'space_flow':diffs[-1]['midpoint_flow']<.002 and diffs[-1]['midpoint_flow']<=diffs[-2]['midpoint_flow'],
        'time_pressure':timediff['pressure']<1e-5,'time_flow':timediff['midpoint_flow']<1e-5,
        'storage':all(r['maximum_sampled_storage_drift_m3']<1e-12 for r in [*reference,half]),
        'storage_derivative':bool(rate<1e-18),'equilibrium':equilibrium<1e-15}
    qualified=all(gates.values())
    comparison=None
    comparison_gates=None
    if qualified:
        trajectory=json.loads(ARCHIVE.read_text())
        if [r['cell_count'] for r in trajectory['runs']]!=[16,32,64,128]:
            raise ValueError('archive grid schedule mismatch')
        comparison=[direct_comparison(r,reference[-1]) for r in trajectory['runs']]
        comparison_gates={'pressure_limit':all(r['maximum_normalized_pressure_error']<.05 for r in comparison),
            'flow_limit':all(r['maximum_normalized_midpoint_flow_error']<.05 for r in comparison),
            'fine_pressure_lower_than_coarse':comparison[-1]['maximum_normalized_pressure_error']<comparison[0]['maximum_normalized_pressure_error'],
            'fine_flow_lower_than_coarse':comparison[-1]['maximum_normalized_midpoint_flow_error']<comparison[0]['maximum_normalized_midpoint_flow_error']}
    report={'schema':'hemo-elastic-cavity-reference-timestep-followup-v1',
        'reference_passed':qualified,'reference_gates':gates,'reference_runs':reference,'finest_half_timestep':half,
        'successive_grid_differences':diffs,'finest_timestep_difference':timediff,
        'equilibrium_max_abs_derivative':equilibrium,'storage_derivative_m3_s':rate,
        'production_comparison':comparison,'production_comparison_gates':comparison_gates,
        'production_comparison_passed':all(comparison_gates.values()) if comparison_gates else None,
        'archived_trajectory_sha256':sha(ARCHIVE),'archived_audit_sha256':sha(ARCHIVE_AUDIT),
        'archived_checks_sha256':sha(ARCHIVE_CHECKS),
        'plan_sha256':sha('docs/elastic-cavity-reference-timestep-followup-plan.md'),'script_sha256':sha(__file__),
        'wave_speed_m_s':WAVE_SPEED,'wave_midpoint_travel_s':L/(2*WAVE_SPEED),
        'python':sys.version,'numpy':np.__version__,'platform':platform.platform(),
        'wall_s':time.monotonic()-start,'max_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
        'scope':'independent linearized 1D vessel, continuous cavity coupling; not a nonlinear or clinical reference'}
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'reference_gates':gates,'grid_differences':diffs,'timestep_difference':timediff,
                      'comparison_gates':comparison_gates,'wall_s':report['wall_s']},indent=2),flush=True)
    return 0 if qualified and comparison_gates and all(comparison_gates.values()) else 1


if __name__=='__main__':
    raise SystemExit(main())
