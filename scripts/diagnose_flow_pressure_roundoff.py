#!/usr/bin/env python3
"""Compare f32 and f64 density reconstruction from frozen f32 populations."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import time
import numpy as np

PLAN=Path('docs/direct-flow-pressure-roundoff-plan.md')
CAMPAIGNS=[('original',Path('data/direct-flow-validation/beltrami-v1'),.005,.05),
           ('holdout',Path('data/direct-flow-validation/continuity-holdout-v1'),.006,.04)]
H=.004;RHO=1060.;NU=.004/RHO


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main(out):
    t0=time.monotonic();out.mkdir(parents=True,exist_ok=False)
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    for p in [PLAN,script]:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    campaigns=[]
    for label,root,amp,duration in CAMPAIGNS:
        d=json.loads((root/'results.json').read_text());contract=json.loads((root/'contract.json').read_text())
        assert sha(root/'contract.json')==d['contract_sha256']
        for name,digest in d['source_sha256'].items():assert sha(root/'sources'/name)==digest,(label,name)
        assert sha(root/'direct_flow_benchmark')==d['binary_sha256']
        campaigns.append((label,root,amp,duration,d,contract))
    contract={'schema':'hemo-pressure-roundoff-contract-v1','plan_sha256':sha(PLAN),
      'script_sha256':sha(script),'campaign_results':{k:sha(root/'results.json') for k,root,*_ in campaigns},
      'cases':'all non-channel Beltrami runs, 30 total','patient_data':False,'acceptance_claim':False}
    with (out/'contract.json').open('x') as f:json.dump(contract,f,indent=2);f.write('\n')
    rows=[];pressure_arrays={};positions=0
    for label,root,amp,duration,campaign,_ in campaigns:
        for run in campaign['runs']:
            if label=='original' and run['report']['case']!='beltrami':continue
            assert run['status']=='completed';name=run['name'];folder=root/name;r=run['report'];n=r['dimensions'][0]
            for filename,digest in run['output_sha256'].items():assert sha(folder/filename)==digest,(name,filename)
            populations=np.fromfile(folder/'trial.f32',dtype='<f4').reshape(n**3,19)
            assert np.isfinite(populations).all()
            saved=np.fromfile(folder/'density.f64',dtype='<f8')
            density32=np.zeros(n**3,dtype=np.float32)
            for q in range(19):np.add(density32,populations[:,q],out=density32)
            rho32=density32.astype('f8')*RHO
            assert np.array_equal(saved,rho32),(label,name,'saved f32 density')
            rho64=np.sum(populations.astype('f8'),axis=1)*RHO
            for index in [0,n**3//2,n**3-1]:
                check=math.fsum(float(v) for v in populations[index])*RHO
                assert abs(rho64[index]-check)<1e-10,(label,name,index)
                positions+=1
            phase=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(phase,phase,phase,indexing='ij')
            velocity=amp*np.exp(-NU*(2*np.pi/H)**2*duration)*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
            speed2=np.sum(velocity*velocity,axis=-1);ref=-RHO/2*(speed2-speed2.mean()); ref=ref.reshape(-1)
            factor=(r['spacing_m']/r['timestep_s'])**2/3
            fields={method:factor*(rho-rho.mean()) for method,rho in [('f32',rho32),('f64',rho64)]}
            refnorm=np.linalg.norm(ref);metrics={}
            for method,p in fields.items():
                projection=float(np.dot(p,ref)/np.dot(ref,ref))
                metrics[method]={'pressure_relative_l2':float(np.linalg.norm(p-ref)/refnorm),
                  'projection':projection,'orthogonal_relative_l2':float(np.linalg.norm(p-projection*ref)/refnorm)}
                pressure_arrays[(label,name,method)]=p
            rows.append({'campaign':label,'name':name,'n':n,'steps':r['steps'],'case':r['case'],
              'backend':'cpu' if name.endswith('-cpu') else 'vulkan',
              'initial_sha256':run['output_sha256']['initial.f32'],'trial_sha256':run['output_sha256']['trial.f32'],
              'reported_density_sha256':run['output_sha256']['density.f64'],'metrics':metrics,
              'f32_vs_f64_pressure_relative_to_reference':float(np.linalg.norm(fields['f32']-fields['f64'])/refnorm),
              'maximum_density_discrepancy_kg_m3':float(np.max(np.abs(rho32-rho64)))})
    assert len(rows)==30 and positions==90
    byname={(row['campaign'],row['name']):row for row in rows};comparisons={}
    for label,root,amp,duration,campaign,_ in campaigns:
        cases=['beltrami'] if label=='original' else ['holdout-control','holdout-continuity']
        n=16 if label=='original' else 24
        base=91 if label=='original' else 164
        for case in cases:
            for method in ['f32','f64']:
                for backend in ['cpu','vulkan']:
                    names=[f'{case}-{n}-{base*k}-{backend}' for k in [1,2,4]]
                    arrays=[pressure_arrays[(label,name,method)] for name in names]
                    phase=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(phase,phase,phase,indexing='ij')
                    v=amp*np.exp(-NU*(2*np.pi/H)**2*duration)*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)
                    v2=np.sum(v*v,axis=-1);pnorm=np.linalg.norm(-RHO/2*(v2-v2.mean()))
                    comparisons[f'{label}_{case}_{backend}_{method}_time']=[float(np.linalg.norm(arrays[i]-arrays[i+1])/pnorm) for i in (0,1)]
                names=[f'{case}-{n}-{base*4}-{b}' for b in ['cpu','vulkan']]
                a,b=[pressure_arrays[(label,name,method)] for name in names]
                comparisons[f'{label}_{case}_{method}_cpu_gpu_4x']=float(np.linalg.norm(a-b)/np.linalg.norm(a))
    result={'schema':'hemo-pressure-roundoff-diagnostic-v1','completed':True,'contract_sha256':sha(out/'contract.json'),
      'run_count':len(rows),'math_fsum_samples':positions,'rows':rows,'comparisons':comparisons,
      'elapsed_s':time.monotonic()-t0,'original_benchmark_passed':False,'clinical_acceptance':False,'general_3d_acceptance':False}
    with (out/'results.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'completed':True,'runs':len(rows),'comparisons':comparisons},indent=2))

if __name__=='__main__':
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args();main(args.output)
