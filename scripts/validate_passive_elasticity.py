#!/usr/bin/env python3
"""Independently audit synthetic tetrahedral elasticity patch fixtures."""
import argparse
import json
import math
import shutil
import subprocess
import time
from pathlib import Path

import numpy as np
import validate_synthetic_shunt as common

PLAN=Path('docs/passive-elasticity-plan.md')


def audit_case(case):
    points=np.array(case['vertices_m']);cells=np.array(case['cells'],dtype=int);u=np.array(case['displacement_m']);reactions=np.array(case['reaction_force_n']);force=np.array(case['nodal_force_n']);e=case['young_modulus_pa'];nu=case['poisson_ratio']
    mu=e/(2*(1+nu));lam=e*nu/((1+nu)*(1-2*nu));internal=np.zeros_like(points);energy=0.;stress_difference=0.;strain_difference=0.
    for ci,indices in enumerate(cells):
        coords=points[indices];edges=(coords[1:]-coords[0]).T;inv=np.linalg.inv(edges);grad=np.empty((4,3));grad[1:]=inv;grad[0]=-np.sum(grad[1:],axis=0)
        grad_u=(u[indices]-u[indices[0]]).T@grad;strain=(grad_u+grad_u.T)/2
        stress=2*mu*strain+lam*np.trace(strain)*np.eye(3);vol=abs(np.linalg.det(edges))/6
        for a,vertex in enumerate(indices):internal[vertex]+=vol*stress@grad[a]
        energy+=.5*vol*np.sum(stress*strain)
        stress_difference=max(stress_difference,float(np.max(np.abs(stress-np.asarray(case['stress_pa'][ci])))))
        strain_difference=max(strain_difference,float(np.max(np.abs(strain-np.asarray(case['strain'][ci])))))
    external=force.copy();face_error=0.;traction_error=0.
    for t in case['tractions']:
        face=case['boundary'][t['face']];ids=face['vertices'];a,b,c=points[ids];cross=np.cross(b-a,c-a);area=np.linalg.norm(cross)/2;normal=cross/(2*area)
        face_error=max(face_error,abs(area-face['area_m2']),float(np.max(np.abs(normal-np.asarray(face['normal'])))))
        value=np.asarray(t['traction_pa'])
        if case['kind']=='tension':traction_error=max(traction_error,float(np.max(np.abs(value-np.array([1000*normal[0],0.,0.])))))
        for idx in ids:external[idx]+=value*area/3
    mask=np.zeros_like(points,dtype=bool)
    for c in case['constraints']:mask[c['vertex'],c['axis']]=True
    residual=internal-external;reaction_error=float(np.max(np.abs(np.where(mask,residual,0.)-reactions)))
    free_norm=float(np.linalg.norm(np.where(mask,0.,residual)));balance=float(np.max(np.abs(np.sum(external+reactions,axis=0))))
    work=float(np.sum(u*(external+reactions)));virtual_work_error=abs(work-2*energy)
    if case['kind']=='tension':
        exact=np.column_stack((.001*points[:,0],-.0003*points[:,1],-.0003*points[:,2]));target=np.diag([1000.,0.,0.]);expected_energy=.5
    else:
        exact=np.column_stack((.001*points[:,1],np.zeros(len(points)),np.zeros(len(points))));target=np.array([[0.,mu*.001,0.],[mu*.001,0.,0.],[0.,0.,0.]]);expected_energy=.5*mu*.001**2
    displacement_error=float(np.max(np.abs(u-exact)));stress_error=float(max(np.max(np.abs(np.asarray(s)-target)) for s in case['stress_pa']))
    energy=float(energy);expected_energy=float(expected_energy);virtual_work_error=float(virtual_work_error);face_error=float(face_error)
    checks={'displacement':displacement_error<=1e-9,'stress':stress_error<=1e-3,'energy':abs(energy-expected_energy)<=1e-8 and abs(energy-case['energy_j'])<=1e-8,
      'free_residual':free_norm<=1e-6,'net_force':balance<=1e-6,'reaction':reaction_error<=1e-6,'virtual_work':virtual_work_error<=1e-8,
      'geometry_traction':face_error<=1e-12 and traction_error<=1e-8,'reported_fields':stress_difference<=1e-5 and strain_difference<=1e-10}
    checks={k:bool(v) for k,v in checks.items()}
    return {'case':case['kind'],'n':case['n'],'checks':checks,'passed':all(checks.values()),'displacement_max_m':displacement_error,
      'stress_max_pa':stress_error,'strain_energy_j':energy,'reference_energy_j':expected_energy,'free_residual_n':free_norm,'net_force_n':balance,
      'reaction_max_n':reaction_error,'virtual_work_error_j':virtual_work_error,'geometry_max_error':face_error,'reported_stress_max_pa':stress_difference,
      'iterations':case['iterations'],'solver_wall_s':case['wall_s']}


def main(out):
    start=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    paths=[PLAN,Path('scripts/validate_passive_elasticity.py'),Path('scripts/validate_synthetic_shunt.py'),Path('Cargo.toml'),Path('Cargo.lock'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md')]
    for crate in ('hemo-core','hemo-geom','hemo-mechanics'):paths += [p for p in (Path('crates')/crate).rglob('*') if p.is_file()]
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    build=['cargo','+1.99.0','build','--release','-p','hemo-mechanics','--example','elasticity_patch','--locked','--offline']
    build_result=subprocess.run(build,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=120,check=False)
    (out/'build.stdout').write_bytes(build_result.stdout);(out/'build.stderr').write_bytes(build_result.stderr)
    if build_result.returncode:raise RuntimeError('fixture build failed')
    exe=out/'elasticity-patch';shutil.copy2('target/release/examples/elasticity_patch',exe)
    run=common.execute([str(exe)],out/'fixtures.json',out/'fixture.stderr',start+1800)
    if run['exit_code']!=0 or not run['resource_passed']:raise RuntimeError('fixture run failed')
    raw=json.loads((out/'fixtures.json').read_text());cases=[audit_case(case) for case in raw['cases']]
    complete=len(cases)==3 and [(x['case'],x['n']) for x in cases]==[('tension',2),('tension',4),('shear',2)]
    assert all(common.sha(p)==h for p,h in hashes.items())
    report={'schema':'passive-elasticity-verification-v1','passed':complete and all(c['passed'] for c in cases),'cases':cases,
       'source_sha256':hashes,'binary_sha256':common.sha(exe),'build_command':build,'run':run,
       'wall_s':time.monotonic()-start,'fluid_structure_coupling':False,'patient_data':False,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':report['passed'],'cases':cases}),flush=True)
    return report['passed']


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--output',required=True,type=Path);a=p.parse_args()
    raise SystemExit(0 if main(a.output) else 2)
