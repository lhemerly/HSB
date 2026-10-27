#!/usr/bin/env python3
"""Independent audit of the saved-state pressure reconstruction diagnostic."""
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation/pressure-roundoff-v1')
ORIGINAL=Path('data/direct-flow-validation/beltrami-v1');HOLD=Path('data/direct-flow-validation/continuity-holdout-v1')
H=.004;RHO=1060.;NU=.004/1060.


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def audit():
    result=json.loads((ROOT/'results.json').read_text());contract=json.loads((ROOT/'contract.json').read_text())
    assert sha(ROOT/'contract.json')==result['contract_sha256'] and result['run_count']==30
    assert sha(ORIGINAL/'results.json')==contract['campaign_results']['original'] and sha(HOLD/'results.json')==contract['campaign_results']['holdout']
    assert sha(ROOT/'sources/docs/direct-flow-pressure-roundoff-plan.md')==contract['plan_sha256']
    assert sha(ROOT/'sources/scripts/diagnose_flow_pressure_roundoff.py')==contract['script_sha256']
    arrays={};maxdiff=0.;samples=0
    for row in result['rows']:
        root=ORIGINAL if row['campaign']=='original' else HOLD;name=row['name'];n=row['n'];steps=row['steps']
        amp=.005 if row['campaign']=='original' else .006;t=.05 if row['campaign']=='original' else .04
        pop=np.fromfile(root/name/'trial.f32',dtype='<f4').reshape(-1,19)
        assert sha(root/name/'trial.f32')==row['trial_sha256'] and sha(root/name/'density.f64')==row['reported_density_sha256']
        rho64=np.array([math.fsum(map(float,pop[i])) for i in [0,len(pop)//2,len(pop)-1]])*RHO;samples+=3
        rho_vec=np.sum(pop.astype('f8'),axis=1)*RHO
        assert np.max(np.abs(rho64-rho_vec[[0,len(pop)//2,len(pop)-1]]))<1e-10
        rho32=np.fromfile(root/name/'density.f64',dtype='<f8')
        phase=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(phase,phase,phase,indexing='ij')
        v=amp*np.exp(-NU*(2*np.pi/H)**2*t)*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
        speed=np.sum(v*v,axis=-1);ref=(-RHO/2*(speed-speed.mean())).reshape(-1)
        factor=(H/n/(t/steps))**2/3;norm=np.linalg.norm(ref)
        for mode,rho in [('f32',rho32),('f64',rho_vec)]:
            p=factor*(rho-rho.mean());error=np.linalg.norm(p-ref)/norm;projection=np.dot(p,ref)/np.dot(ref,ref)
            orth=np.linalg.norm(p-projection*ref)/norm;previous=row['metrics'][mode]
            maxdiff=max(maxdiff,abs(error-previous['pressure_relative_l2']),abs(projection-previous['projection']),abs(orth-previous['orthogonal_relative_l2']))
            arrays[(row['campaign'],name,mode)]=p
        assert maxdiff<1e-12
        disagreement=np.linalg.norm(arrays[(row['campaign'],name,'f32')]-arrays[(row['campaign'],name,'f64')])/norm
        assert abs(disagreement-row['f32_vs_f64_pressure_relative_to_reference'])<1e-12
    assert samples==90
    return {'schema':'hemo-pressure-roundoff-independent-audit-v1','passed':True,'script_sha256':sha(__file__),
      'results_sha256':sha(ROOT/'results.json'),'runs':30,'independent_fsum_samples':samples,'max_metric_difference':maxdiff,
      'original_benchmark_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=audit()
    with a.output.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(r))
