#!/usr/bin/env python3
"""Independent manufactured elasticity, load and refinement verification."""
import argparse
import json
import math
import resource
import shutil
import time
from pathlib import Path

import numpy as np
import validate_synthetic_shunt as common


def quadrature():
    # Duffy transform from [0,1]^3 to the reference tetrahedron. Four-point
    # Gauss-Legendre exactly integrates all polynomial terms used here.
    x, w = np.polynomial.legendre.leggauss(4)
    x = (x + 1.) / 2.
    w = w / 2.
    bary, weights = [], []
    for i, r in enumerate(x):
        for j, s in enumerate(x):
            for k, t in enumerate(x):
                bary.append([1.-r, r*(1.-s), r*s*(1.-t), r*s*t])
                weights.append(6.*w[i]*w[j]*w[k]*r*r*s)
    return np.asarray(bary), np.asarray(weights)


def audit(case):
    p = np.asarray(case['vertices_m']); c = np.asarray(case['cells'], dtype=int)
    u = np.asarray(case['displacement_m']); loads = np.asarray(case['nodal_force_n'])
    reactions = np.asarray(case['reaction_force_n']); e = case['E_pa']; nu = case['nu']; k = case['k_per_m']
    mu = e/(2*(1+nu)); lam = e*nu/((1+nu)*(1-2*nu))
    coeff = 2*k*np.array([lam+2*mu, lam, lam])
    xyz = p[c]; edge = np.transpose(xyz[:, 1:] - xyz[:, :1], (0, 2, 1))
    vol = np.abs(np.linalg.det(edge))/6
    inv = np.linalg.inv(edge); grad = np.concatenate((-np.sum(inv,axis=1)[:,None,:], inv),axis=1)
    gu = np.einsum('cai,caj->cij', u[c]-u[c[:,0]][:,None,:], grad)
    strain = (gu+gu.transpose(0,2,1))/2
    stress = 2*mu*strain + lam*np.trace(strain,axis1=1,axis2=2)[:,None,None]*np.eye(3)
    internal = np.zeros_like(p)
    cell_force = np.einsum('cij,caj,c->cai', stress, grad, vol)
    for a in range(4): np.add.at(internal, c[:,a], cell_force[:,a])
    expected_load = np.zeros_like(p)
    for a in range(4): np.add.at(expected_load[:,0], c[:,a], -coeff[0]*vol/4)
    boundary = case['boundary']; ids = np.array([f['vertices'] for f in boundary],dtype=int)
    normals = np.asarray([f['normal'] for f in boundary]); areas = np.asarray([f['area_m2'] for f in boundary])
    face_xyz = p[ids]; cross = np.cross(face_xyz[:,1]-face_xyz[:,0], face_xyz[:,2]-face_xyz[:,0])
    area = np.linalg.norm(cross,axis=1)/2; normal = cross/(2*area[:,None])
    traction = face_xyz[:,:,0,None]*coeff[None,None,:]*normal[:,None,:]
    for a in range(3):
        part = area[:,None]/12*(2*traction[:,a]+traction[:,(a+1)%3]+traction[:,(a+2)%3])
        np.add.at(expected_load, ids[:,a], part)
    fixed = np.repeat((p[:,0]==0)[:,None],3,axis=1)
    residual = internal-loads
    independent_reaction = np.where(fixed,residual,0.)
    free_residual = float(np.linalg.norm(np.where(fixed,0.,residual)))
    net_force = float(np.linalg.norm(np.sum(loads+reactions,axis=0)))
    quad, weight = quadrature()
    qxyz = np.einsum('qa,cai->cqi',quad,xyz)
    qu = np.einsum('qa,cai->cqi',quad,u[c])
    exact_u = np.zeros_like(qu); exact_u[:,:,0] = k*qxyz[:,:,0]**2
    exact_stress = np.zeros((len(c),len(weight),3,3))
    for a in range(3): exact_stress[:,:,a,a] = coeff[a]*qxyz[:,:,0]
    l2u = math.sqrt(float(np.einsum('c,q,cq->',vol,weight,np.sum((qu-exact_u)**2,axis=2))))
    l2s = math.sqrt(float(np.einsum('c,q,cq->',vol,weight,np.sum((stress[:,None,:,:]-exact_stress)**2,axis=(2,3)))))
    relative_u = l2u/(k/math.sqrt(5)); relative_s = l2s/math.sqrt(float(np.dot(coeff,coeff)/3))
    geom_err = max(float(np.max(abs(area-areas))),float(np.max(abs(normal-normals))))
    load_err = float(np.max(abs(expected_load-loads)))
    reaction_err = float(np.max(abs(independent_reaction-reactions)))
    stress_err = float(np.max(abs(stress-np.asarray(case['stress_pa']))))
    support_err = float(np.max(abs(np.where(fixed,u,0.))))
    max_strain = float(np.max(np.linalg.norm(strain,axis=(1,2))))
    checks = {'geometry':geom_err <= 1e-12, 'load':load_err <= 1e-6, 'reaction':reaction_err <= 1e-6,
              'reported_stress':stress_err <= 1e-5, 'free_residual':free_residual <= 1e-5,
              'force_balance':net_force <= 1e-5, 'support':support_err <= 1e-12, 'strain':max_strain <= 0.05}
    return {'n':case['n'],'checks':checks,'l2_displacement_m':l2u,'relative_l2_displacement':relative_u,
       'l2_stress_pa':l2s,'relative_l2_stress':relative_s,'free_residual_n':free_residual,'net_force_n':net_force,
       'load_max_difference_n':load_err,'reaction_max_difference_n':reaction_err,'reported_stress_max_difference_pa':stress_err,
       'maximum_strain':max_strain,'iterations':case['iterations'],'solver_wall_s':case['wall_s']}


def main(out):
    start=time.monotonic(); out.mkdir(parents=True,exist_ok=False)
    paths=[Path(p) for p in ('docs/passive-elasticity-refinement-plan.md','HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md',
        'Cargo.toml','Cargo.lock','scripts/validate_elasticity_refinement.py','scripts/validate_synthetic_shunt.py')]
    for crate in ('hemo-core','hemo-geom','hemo-mechanics'):
        paths.extend(p for p in (Path('crates')/crate).rglob('*') if p.is_file())
    hashes={str(p):common.sha(p) for p in paths}
    for p in paths:
        target=out/'sources'/p; target.parent.mkdir(parents=True,exist_ok=True); shutil.copyfile(p,target)
    build=['cargo','+1.99.0','build','--release','-p','hemo-mechanics','--example','elasticity_refinement','--locked','--offline']
    build_result=common.execute(build,out/'build.stdout',out/'build.stderr',start+1800)
    if build_result['exit_code'] or not build_result['resource_passed']: raise RuntimeError('build failed')
    exe=out/'elasticity-refinement'; shutil.copy2('target/release/examples/elasticity_refinement',exe)
    run=common.execute([str(exe)],out/'fixtures.json',out/'fixture.stderr',start+1800)
    if run['exit_code'] or not run['resource_passed']: raise RuntimeError('fixture failed')
    raw=json.loads((out/'fixtures.json').read_text()); rows=[audit(c) for c in raw['cases']]
    disp_order=[math.log(a['l2_displacement_m']/b['l2_displacement_m'],2) for a,b in zip(rows,rows[1:])]
    stress_order=[math.log(a['l2_stress_pa']/b['l2_stress_pa'],2) for a,b in zip(rows,rows[1:])]
    checks={'case_ids':[r['n'] for r in rows]==[2,4,8], 'cases':all(all(r['checks'].values()) for r in rows),
       'displacement_orders':all(x>=1.5 for x in disp_order),'stress_orders':all(x>=0.8 for x in stress_order),
       'finest_displacement':rows[-1]['relative_l2_displacement']<=0.05,'finest_stress':rows[-1]['relative_l2_stress']<=0.2,
       'source_unchanged':all(common.sha(p)==h for p,h in hashes.items()),
       'audit_resources':time.monotonic()-start<=120 and resource.getrusage(resource.RUSAGE_SELF).ru_maxrss<=2*1024*1024}
    result={'schema':'elasticity-manufactured-refinement-v1','passed':all(checks.values()),'checks':checks,'cases':rows,
       'displacement_orders':disp_order,'stress_orders':stress_order,'source_sha256':hashes,'binary_sha256':common.sha(exe),
       'build':build_result,'run':run,'audit_peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
       'wall_s':time.monotonic()-start,'patient_data':False,'clinical_acceptance':False}
    (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'checks':checks,'cases':rows,'displacement_orders':disp_order,'stress_orders':stress_order}),flush=True)
    return result['passed']


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    raise SystemExit(0 if main(args.output) else 2)
