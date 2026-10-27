#!/usr/bin/env python3
"""Independent reconstruction of adjusted initial states and three-backend results."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation/centered-continuity-original-v1');OLD=Path('data/direct-flow-validation/beltrami-v1')
CENTERED=Path('data/direct-flow-validation/centered-vulkan-v1');EXPLORATORY=Path('data/direct-flow-validation/initialization-experiment-v2')
H=.004;RHO=1060.;NU=.004/1060.;A=.005
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.asarray([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def velocity(x,y,z,t):
    return A*np.exp(-NU*(2*np.pi/H)**2*t)*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1)


def audit():
    d=json.loads((ROOT/'results.json').read_text());c=json.loads((ROOT/'contract.json').read_text())
    assert d['completed'] and len(d['runs'])==15 and d['original_frozen_benchmark_failed'] and d['initial_conditions_altered']
    assert sha(ROOT/'contract.json')==d['contract_sha256'] and sha(OLD/'results.json')==c['baseline_results_sha256']
    assert sha(CENTERED/'contract.json')==c['centered_contract_sha256'] and sha(CENTERED/'results.json')==c['centered_results_sha256']
    for p,h in d['source_sha256'].items():assert sha(ROOT/'sources'/p)==h,p
    for kind,h in c['binary_sha256'].items():assert sha(ROOT/(kind+'-executable'))==h
    maximum={'initial_increment':0.,'density_kg_m3':0.,'velocity_m_s':0.,'metric':0.};results={};count=0
    for n,s in c['cases']:
        item=c['inputs'][f'{n}-{s}'];path=Path(item['path']);assert sha(path)==item['sha256']
        old=OLD/f'beltrami-{n}-{s}-cpu/initial.f32';assert sha(old)==item['unmodified_sha256']
        if (n,s) in [(8,23),(16,91),(32,363)]:assert sha(path)==sha(EXPLORATORY/f'continuity-{n}/initial.f32') and item['matches_prior_nominal_experiment']
        phase=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(phase,phase,phase,indexing='ij');points=[x,y,z];v=velocity(*points,0.);eps=1e-6;derivatives=[]
        for j in range(3):
            a=points.copy();b=points.copy();a[j]=points[j]+eps;b[j]=points[j]-eps
            derivatives.append((velocity(*a,0.)-velocity(*b,0.))/(2*eps)*(2*np.pi/H))
        grad=np.stack(derivatives,axis=-1);dt=.05/s;h=H/n;dens=1-1.5*(dt/h)**2*(np.sum(v*v,axis=-1)-3*A*A)
        drho=-3*(dt/h)**2*np.sum(v[..., :,None]*grad,axis=-2);du=-NU*drho/dens[...,None]
        inc=np.zeros((n,n,n,19),dtype='f8')
        for q,cq in enumerate(C):
            for j in range(3):inc[...,q]+=3*W[q]*dens*(dt/h)*int(cq[j])*du[...,j]
        before=np.fromfile(old,dtype='<f4').reshape(n,n,n,19);after=np.fromfile(path,dtype='<f4').reshape(before.shape)
        error=np.abs(after.astype('f8')-before.astype('f8')-inc);maximum['initial_increment']=max(maximum['initial_increment'],float(error.max()))
        assert np.all(error<=np.spacing(after).astype('f8')*.501+1e-12)
    for row in d['runs']:
        assert row['status']=='completed' and row['resource_passed'];name=row['name'];kind=row['kind'];r=row['report'];n=r['n'];s=r['total_steps'];h=r['spacing_m'];dt=r['timestep_s']
        assert row['initial_sha256']==c['inputs'][f'{n}-{s}']['sha256'];folder=ROOT/name
        for f,hsh in row['output_sha256'].items():assert sha(folder/f)==hsh,(name,f);count+=1
        f=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(-1,19);assert np.isfinite(f).all()
        if kind!='f64':
            g=np.fromfile(folder/'shifted.f32',dtype='<f4').reshape(-1,19).astype('f8');assert np.array_equal(g+W,f)
        rho=f.sum(axis=1);u=(f@C)/rho[:,None]*(h/dt)
        density=np.fromfile(folder/'density.f64',dtype='<f8');v=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(-1,3)
        maxrho=float(np.max(np.abs(rho*RHO-density)));maxv=float(np.max(np.abs(u-v)))
        maximum['density_kg_m3']=max(maximum['density_kg_m3'],maxrho);maximum['velocity_m_s']=max(maximum['velocity_m_s'],maxv)
        assert maxrho<2e-12 and maxv<1e-14 and np.all(density>0) and r['maximum_mach']<=.15 and r['relative_mass_drift']<=.002
        if kind=='vulkan':
            assert r['backend']['api']=='Vulkan' and r['backend']['device_type'] in ('DiscreteGpu','IntegratedGpu','VirtualGpu')
            assert row['vram_samples']>0 and row['total_vram_bytes']-row['peak_sampled_device_wide_vram_bytes']>=1024**3 and r['timing']['allocated_gpu_buffer_bytes']<=128*1024**2
        phase=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(phase,phase,phase,indexing='ij');ref=velocity(x,y,z,.05).reshape(-1,3)
        speed=np.sum(ref*ref,axis=-1);pref=-RHO/2*(speed-speed.mean());p=(h/dt)**2/3*(density-density.mean());pn=np.linalg.norm(pref);vn=np.linalg.norm(ref)
        pe=float(np.linalg.norm(p-pref)/pn);ve=float(np.linalg.norm(v-ref)/vn);m=d['metrics'][name]
        maximum['metric']=max(maximum['metric'],abs(pe-m['pressure_relative_l2']),abs(ve-m['velocity_relative_l2']));assert maximum['metric']<1e-12
        grid=v.reshape(n,n,n,3);div=sum((np.roll(grid[...,j],-1,axis=2-j)-np.roll(grid[...,j],1,axis=2-j))/(2*h) for j in range(3))
        normdiv=float(H*np.sqrt(np.mean(div**2))/np.sqrt(np.mean(np.sum(grid*grid,axis=-1))));assert abs(normdiv-m['normalized_discrete_divergence'])<1e-12
        results[name]={'p':p,'v':v,'pn':pn,'vn':vn,'pe':pe,'ve':ve,'div':normdiv}
    gates={};analytic={}
    for n,s in c['cases']:
        local={k:results[f'{n}-{s}-{k}'] for k in ['f64','cpu','vulkan']};r=local['f64'];details={}
        for kind in ['cpu','vulkan']:
            details[kind+'_pressure_vs_f64']=float(np.linalg.norm(local[kind]['p']-r['p'])/r['pn'])
            details[kind+'_velocity_vs_f64']=float(np.linalg.norm(local[kind]['v']-r['v'])/r['vn'])
        details['cpu_gpu_pressure']=float(np.linalg.norm(local['cpu']['p']-local['vulkan']['p'])/r['pn'])
        details['cpu_gpu_velocity']=float(np.linalg.norm(local['cpu']['v']-local['vulkan']['v'])/r['vn'])
        details['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs(local['cpu']['v']-local['vulkan']['v'])))
        for key,val in details.items():assert abs(val-d['comparisons'][f'{n}-{s}'][key])<1e-12
        ok=all(details[k+'_pressure_vs_f64']<=.01 and details[k+'_velocity_vs_f64']<=.005 for k in ['cpu','vulkan']) and details['cpu_gpu_pressure']<=.005 and details['cpu_gpu_velocity']<=.005 and details['cpu_gpu_velocity_max_m_s']<=1e-4
        assert bool(ok)==d['gates'][f'{n}-{s}'];gates[f'{n}-{s}']=bool(ok)
    for kind in ['f64','cpu','vulkan']:
        r=[results[f'{n}-{s}-{kind}'] for n,s in [(8,23),(16,91),(32,363)]];v=[x['ve'] for x in r];p=[x['pe'] for x in r]
        refine=v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and p[0]>p[1]>p[2]
        fine=v[2]<=.05 and p[2]<=.2 and r[2]['div']<=.05
        rr=[results[f'16-{s}-{kind}'] for s in [91,182,364]];diff=[np.linalg.norm(rr[i]['v']-rr[i+1]['v'])/rr[i]['vn'] for i in (0,1)]
        ok=bool(refine and fine and diff[1]<=.02 and diff[1]<=diff[0]);assert ok==d['analytical_gates'][kind];analytic[kind]=ok
    assert all(gates.values())==d['comparison_gates_passed'] and all(analytic.values())==d['analytical_gates_passed']
    return {'schema':'hemo-centered-continuity-independent-audit-v1','passed':True,'script_sha256':sha(__file__),
      'results_sha256':sha(ROOT/'results.json'),'runs':15,'files_verified':count,'comparison_gates':gates,'analytical_gates':analytic,
      'max_reconstruction_discrepancy':maximum,'nominal_inputs_match_earlier_experiment':True,
      'original_frozen_benchmark_failed':True,'initial_conditions_altered':True,'independent_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();r=audit()
    with a.output.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(r))
