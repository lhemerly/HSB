#!/usr/bin/env python3
"""Compare archived and corrected periodic pressure on analytical boosts and saved fields."""
import hashlib,json,subprocess,time
from pathlib import Path
import numpy as np
from translated_abc_reference import field,T

ROOT=Path('data/direct-flow-validation/periodic-pressure-translation-v2')
OLD=ROOT/'old-periodic-pressure-fixture'; NEW=Path('target/release/examples/periodic_pressure_fixture')
ABC=Path('data/direct-flow-validation/translated-abc-pressure-v2')

def sha(path): return hashlib.sha256(Path(path).read_bytes()).hexdigest()
def run(binary,n,input_path,out):
    cmd=[str(binary),str(n),'.004','1060',str(input_path),str(out)]
    result=subprocess.run(cmd,check=True,capture_output=True,text=True,timeout=60)
    return json.loads(result.stdout),np.fromfile(out/'pressure.f64','<f8').reshape(n,n,n),np.fromfile(out/'velocity.f64','<f8').reshape(n,n,n,3)
def relative(a,b): return float(np.linalg.norm(a)/np.linalg.norm(b))
def main():
    start=time.monotonic(); root=ROOT/'analytical';root.mkdir(exist_ok=False); n=12;q=2*np.pi*(np.arange(n)+.5)/n;z,y,x=np.meshgrid(q,q,q,indexing='ij')
    rows=[]
    for name,amp,drift in [('zero',.005,[0,0,0]),('large_background',.005,[100,-75,25]),('weak_fluctuation',.000001,[.5,-.375,.125])]:
        u=np.stack([amp*np.sin(x)*np.cos(y),-amp*np.cos(x)*np.sin(y),np.zeros_like(x)],axis=-1); v=u+np.array(drift); p=1060*amp*amp/4*(np.cos(2*x)+np.cos(2*y));p-=p.mean()
        inp=root/(name+'.f64'); v.astype('<f8').tofile(inp); rec={'case':name,'amplitude_m_s':amp,'drift_m_s':drift,'input_sha256':sha(inp),'relative_input_quantization':relative(v-np.array(drift)-u,u),'results':{}}
        for label,binary in [('old',OLD),('new',NEW)]:
            out=root/(name+'-'+label); meta,press,projected=run(binary,n,inp,out)
            rec['results'][label]={'relative_pressure_error':relative(press-p,p),'relative_poisson_residual':meta['relative_poisson_residual'],'max_projected_velocity_error_m_s':float(np.max(abs(projected-v))),'pressure_sha256':sha(out/'pressure.f64'),'velocity_sha256':sha(out/'velocity.f64')}
        assert rec['results']['new']['relative_pressure_error']<1e-9 and rec['results']['new']['max_projected_velocity_error_m_s']<1e-11
        rows.append(rec)
    prior=json.loads((ABC/'results.json').read_text()); replays=[]; dest=ROOT/'translated-replay';dest.mkdir(exist_ok=False)
    for r in prior['runs']:
        assert r['status']=='completed';name=r['name']; n=r['report']['dimensions'][0];inp=ABC/name/'velocity.f64'; oldp=ABC/name/'pressure.f64'; oldv=ABC/name/'projected_velocity.f64'
        assert sha(inp)==r['output_sha256']['velocity.f64'] and sha(oldp)==r['output_sha256']['pressure.f64'] and sha(oldv)==r['output_sha256']['projected_velocity.f64']
        meta,p,v=run(NEW,n,inp,dest/name); refu,refp,_,_=field(n,T);pd=relative(p-np.fromfile(oldp,'<f8').reshape(n,n,n),refp);vd=relative(v-np.fromfile(oldv,'<f8').reshape(n,n,n,3),refu)
        assert pd<=1e-9 and vd<=1e-9
        replays.append({'name':name,'n':n,'pressure_difference_normalized':pd,'velocity_difference_normalized':vd,'poisson_residual':meta['relative_poisson_residual'],'input_sha256':sha(inp),'pressure_sha256':sha(dest/name/'pressure.f64'),'velocity_sha256':sha(dest/name/'velocity.f64')})
    report={'schema':'periodic-pressure-translation-check-v1','old_binary_sha256':sha(OLD),'new_binary_sha256':sha(NEW),'plan_sha256':sha('docs/periodic-pressure-translation-plan.md'),'source_sha256':{p:sha(p) for p in ['crates/hemo-solver-3d/src/periodic_pressure.rs','crates/hemo-solver-3d/tests/periodic_pressure.rs','scripts/check_periodic_pressure_translation.py']},'analytical_cases':rows,'translated_abc_saved_results_sha256':sha(ABC/'results.json'),'translated_abc_replays':replays,'passed':True,'seconds':time.monotonic()-start,'original_failed_gates_remain_failed':True,'clinical_acceptance':False}
    with Path('docs/evidence/periodic-pressure-translation-comparison-v2.json').open('x') as f: json.dump(report,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'analytical':rows,'replays':len(replays),'max_replay_pressure':max(r['pressure_difference_normalized'] for r in replays),'passed':True},indent=2))
if __name__=='__main__':main()
