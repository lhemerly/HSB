#!/usr/bin/env python3
"""Independent DFT and matrix-power audit of the saved acoustic diagnostic."""
import argparse,hashlib,json,math,resource,time
from pathlib import Path
import numpy as np

RHO=1060.;H=.004
DIRECTIONS=[(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),
 (1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),
 (0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)]
WEIGHTS=[float(np.float32(1/3))]+[float(np.float32(1/18))]*6+[float(np.float32(1/36))]*12
ROOT=Path('data/direct-flow-validation/initialization-experiment-v2')
def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def decode(values):return np.array([complex(x[0],x[1]) for x in values])

def audit(path):
    start=time.monotonic();report=json.loads((path/'results.json').read_text());issues=[];rows=[]
    if not report['completed'] or not report['resource_passed'] or not report['original_benchmark_still_failed']:issues.append('diagnostic incomplete or status mismatch')
    if report['archive_summary_sha256']!=sha(ROOT/'summary.json'):issues.append('archive summary hash')
    for p,digest in report['source_sha256'].items():
        if sha(path/'sources'/p)!=digest or sha(Path(p))!=digest:issues.append('source hash '+p)
    for p,digest in report['archived_input_sha256'].items():
        if sha(Path(p))!=digest:issues.append('archived data hash '+p)
    wave=[tuple(int(x) for x in k) for k in report['wavevectors_xyz']]
    if len(wave)!=12 or len(set(wave))!=12 or any(sorted(map(abs,k))!=[0,1,1] for k in wave):issues.append('wavevector set')
    for case in report['cases']:
        n=case['n'];steps=case['steps'];omega=case['omega_f32_widened'];shape=(n,n,n,19)
        ca=ROOT/f'control-{n}';cb=ROOT/f'continuity-{n}'
        delta=np.fromfile(cb/'initial.f32',dtype='<f4').astype('f8').reshape(shape)-np.fromfile(ca/'initial.f32',dtype='<f4').astype('f8').reshape(shape)
        z,y,x=np.indices((n,n,n));phase=np.stack([np.exp(-2j*np.pi*(kx*x+ky*y+kz*z)/n) for kx,ky,kz in wave]);normalizer=n**3
        initial=np.einsum('mzyx,zyxq->mq',phase,delta)/normalizer
        operators=[]
        for k in wave:
            mat=np.empty((19,19),dtype=complex)
            for i,ci in enumerate(DIRECTIONS):
                for j,cj in enumerate(DIRECTIONS):
                    dot=sum(a*b for a,b in zip(ci,cj));theta=sum(a*b for a,b in zip(k,cj))*2*math.pi/n
                    mat[i,j]=((1-omega)*(i==j)+omega*WEIGHTS[i]*(1+3*dot))*complex(math.cos(theta),-math.sin(theta))
            operators.append(mat)
        old=json.loads((ca/'trace'/'trace.json').read_text());new=json.loads((cb/'trace'/'trace.json').read_text())
        frame_map={f['step']:f for f in case['frames']};observed=[];predicted=[];max_obs=0.;max_pred=0.
        cs2=((H/n)/(.05/steps))**2/3.
        for f1,f2 in zip(old['frames'],new['frames']):
            step=f1['step'];saved=frame_map[step]
            rho_a=np.fromfile(ca/'trace'/f1['density'],dtype='<f8').reshape(n,n,n);rho_b=np.fromfile(cb/'trace'/f2['density'],dtype='<f8').reshape(n,n,n)
            obs=cs2*np.einsum('mzyx,zyx->m',phase,rho_b-rho_a)/normalizer
            pred=np.array([cs2*RHO*np.sum(np.linalg.matrix_power(matrix,step)@initial[i]) for i,matrix in enumerate(operators)])
            max_obs=max(max_obs,float(np.max(np.abs(obs-decode(saved['observed_modes_pa'])))))
            max_pred=max(max_pred,float(np.max(np.abs(pred-decode(saved['predicted_modes_pa'])))))
            if step>0:observed.append(obs);predicted.append(pred)
        obs=np.array(observed);pred=np.array(predicted);denom=float(np.linalg.norm(obs));ratio=float(np.linalg.norm(pred-obs)/denom) if denom>1e-15 else None
        if max_obs>1e-10 or max_pred>1e-10 or ratio is None or abs(ratio-case['relative_error'])>1e-8:issues.append('mode reconstruction '+str(n))
        if (ratio is not None and ratio<=.30)!=case['diagnostic_agreement']:issues.append('threshold mismatch '+str(n))
        rows.append({'n':n,'relative_error':ratio,'max_observed_mode_error_pa':max_obs,'max_predicted_mode_error_pa':max_pred})
        print(json.dumps(rows[-1]),flush=True)
    elapsed=time.monotonic()-start;rss=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss
    return {'schema':'beltrami-discrete-acoustics-audit-v1','passed':not issues and len(rows)==3 and elapsed<=120 and rss<=2*1024*1024,
        'issues':issues,'results_sha256':sha(path/'results.json'),'audit_script_sha256':sha(Path(__file__)),'cases':rows,
        'elapsed_s':elapsed,'peak_rss_kib':rss,'original_benchmark_still_failed':True,'independent_acceptance':False}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=audit(a.input);a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'passed':result['passed'],'issues':result['issues']}));raise SystemExit(0 if result['passed'] else 2)
