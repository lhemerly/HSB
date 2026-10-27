#!/usr/bin/env python3
"""Recalculate manufactured L2 norms using barycentric moments, not quadrature."""
import argparse
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def moment(indices):
    # Uniform barycentric coordinates on a tetrahedron follow Dirichlet(1,1,1,1).
    counts=[indices.count(i) for i in range(4)]
    numerator=math.prod(math.factorial(count) for count in counts)
    denominator=math.prod(range(4,4+len(indices)))
    return numerator/denominator


def norms(case):
    p=np.asarray(case['vertices_m']); ids=np.asarray(case['cells'],dtype=int); u=np.asarray(case['displacement_m'])
    coords=p[ids]; uc=u[ids]; x=coords[:,:,0]
    edge=np.transpose(coords[:,1:]-coords[:,:1],(0,2,1)); volume=np.abs(np.linalg.det(edge))/6
    inv=np.linalg.inv(edge);grad=np.concatenate((-inv.sum(axis=1)[:,None,:],inv),axis=1)
    gu=np.einsum('cai,caj->cij',uc,grad);strain=(gu+gu.transpose(0,2,1))/2
    e=1e6;nu=.3;k=.001;mu=e/(2*(1+nu));lam=e*nu/((1+nu)*(1-2*nu))
    stress=2*mu*strain+lam*np.trace(strain,axis1=1,axis2=2)[:,None,None]*np.eye(3)
    coeff=2*k*np.array([lam+2*mu,lam,lam]); n=len(ids)
    u2=np.zeros(n);uxx=np.zeros(n);x2=np.zeros(n);x4=np.zeros(n)
    for i,j in itertools.product(range(4),repeat=2):
        m=moment((i,j));u2+=m*np.sum(uc[:,i,:]*uc[:,j,:],axis=1);x2+=m*x[:,i]*x[:,j]
    for i,j,h in itertools.product(range(4),repeat=3):
        uxx+=moment((i,j,h))*uc[:,i,0]*x[:,j]*x[:,h]
    for i,j,h,l in itertools.product(range(4),repeat=4):
        x4+=moment((i,j,h,l))*x[:,i]*x[:,j]*x[:,h]*x[:,l]
    du2=u2-2*k*uxx+k*k*x4
    mean_x=x.mean(axis=1)
    ds2=np.sum(stress*stress,axis=(1,2))-2*np.einsum('ci,i->c',np.diagonal(stress,axis1=1,axis2=2),coeff)*mean_x+np.dot(coeff,coeff)*x2
    return math.sqrt(float(np.dot(volume,du2))),math.sqrt(float(np.dot(volume,ds2)))


def main(out):
    root=Path('data/elasticity-refinement-fine-v1');raw_path=root/'fixtures.json';results_path=root/'results.json'
    previous_path=Path('data/elasticity-refinement-v1/results.json')
    raw=json.loads(raw_path.read_text());report=json.loads(results_path.read_text());previous=json.loads(previous_path.read_text())
    if raw['schema']!='elasticity-refinement-v1' or [c['n'] for c in raw['cases']]!=[2,4,8,16]:raise RuntimeError('case identity')
    checks={'fixture_sha':digest(raw_path)==report['run']['stdout_sha256'],
      'prior_sha':digest(previous_path)==report['prior_results_sha256'],'original_gate_still_failed':not previous['passed'],
      'followup_passed':report['passed'],'materials':all(c['E_pa']==1e6 and c['nu']==.3 and c['k_per_m']==.001 for c in raw['cases']),
      'grid_sizes':all(len(c['cells'])==6*c['n']**3 and len(c['vertices_m'])==(c['n']+1)**3 for c in raw['cases'])}
    rows=[]
    for case,old in zip(raw['cases'],report['cases']):
        u,s=norms(case);du=abs(u-old['l2_displacement_m'])/u;ds=abs(s-old['l2_stress_pa'])/s
        rows.append({'n':case['n'],'displacement_l2_m':u,'stress_l2_pa':s,'displacement_relative_difference':du,'stress_relative_difference':ds})
    checks['independent_norms']=all(r['displacement_relative_difference']<=1e-9 and r['stress_relative_difference']<=1e-9 for r in rows)
    checks['sources_unchanged']=all(digest(Path(p))==h for p,h in report['source_sha256'].items())
    result={'schema':'elasticity-refinement-independent-audit-v1','passed':all(checks.values()),'checks':checks,'cases':rows,
       'results_sha256':digest(results_path),'fixture_sha256':digest(raw_path),'script_sha256':digest(Path(__file__))}
    out.parent.mkdir(parents=True,exist_ok=True)
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True);return result['passed']


if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    raise SystemExit(0 if main(args.output) else 2)
