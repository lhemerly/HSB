#!/usr/bin/env python3
"""Independent Taylor-Green seed, moment and analytical gate audit."""
import argparse,hashlib,json,math
from pathlib import Path
import numpy as np

ROOT=Path('data/direct-flow-validation/voxel-taylor-v1');PREVIOUS=Path('data/direct-flow-validation/voxel-adapter-v2');F64=Path('data/direct-flow-validation/centered-tube-v1')
H=.004;RHO=1060.;NU=.004/RHO;A=.004;T=.05;K=2*np.pi/H
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],[1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],[0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.asarray([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def reference(n,t):
    a=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(a,a,a,indexing='ij');decay=np.exp(-2*NU*K*K*t)
    v=A*decay*np.stack((np.sin(x)*np.cos(y),-np.cos(x)*np.sin(y),np.zeros_like(x)),axis=-1)
    p=.25*RHO*A*A*decay**2*(np.cos(2*x)+np.cos(2*y));return v,p-p.mean(),x,y


def audit():
    d=json.loads((ROOT/'results.json').read_text());c=json.loads((ROOT/'contract.json').read_text());pre=json.loads((ROOT/'preflight.json').read_text())
    assert d['completed'] and len(d['runs'])==30 and pre['passed'] and sha(ROOT/'contract.json')==d['contract_sha256'] and sha(ROOT/'preflight.json')==d['preflight_sha256']
    assert sha(ROOT/'analytical-check.json')==d['analytical_check_sha256'] and sha(PREVIOUS/'results.json')==c['prior_voxel_results_sha256']
    assert sha(F64/'contract.json')==c['f64_source_contract_sha256']
    for p,h in d['source_sha256'].items():assert sha(ROOT/'sources'/p)==h,p
    for k,h in c['binary_sha256'].items():assert sha(ROOT/(k+'-executable'))==h
    for backend in ['cpu','vulkan']:
        for name,passed in pre['tube_exact_replay'][backend].items():assert passed and sha(ROOT/f'tube-12-62-{backend}'/name)==sha(PREVIOUS/f'tube-12-62-{backend}'/name)
    # Verify the specified sign and solution by independent symbolic derivatives.
    max_symbolic=0.
    for x,y in [(0.17*H,0.31*H),(0.43*H,0.11*H),(0.72*H,0.62*H)]:
        q=math.exp(-2*NU*K*K*.017);sx,cx=math.sin(K*x),math.cos(K*x);sy,cy=math.sin(K*y),math.cos(K*y)
        u=A*sx*cy*q;v=-A*cx*sy*q;ux=A*K*cx*cy*q;uy=-A*K*sx*sy*q;vx=A*K*sx*sy*q;vy=-A*K*cx*cy*q
        px=-.5*RHO*A*A*K*math.sin(2*K*x)*q*q;py=-.5*RHO*A*A*K*math.sin(2*K*y)*q*q
        rx=-2*NU*K*K*u+u*ux+v*uy+px/RHO+2*NU*K*K*u
        ry=-2*NU*K*K*v+u*vx+v*vy+py/RHO+2*NU*K*K*v
        max_symbolic=max(max_symbolic,abs(ux+vy)/(A*K),math.hypot(rx,ry)/(A*A*K))
    assert max_symbolic<1e-12
    max_seed_rho=max_seed_v=max_density=max_velocity=max_metric=0.;count=0;data={};device={}
    for variant in ['equilibrium','continuity']:
        for n,s in c['cases']:
            seed=ROOT/variant/f'seed-{n}-{s}'/'initial.f32';info=d['seeds'][f'{variant}-{n}-{s}'];assert sha(seed)==info['sha256']
            assert json.loads((seed.parent/'report.json').read_text())==info['report']
            f=np.fromfile(seed,dtype='<f4').astype('f8').reshape(n,n,n,19);rho=f.sum(axis=-1);mom=np.einsum('...q,qa->...a',f,C);h=H/n;dt=T/s;actual=mom/rho[...,None]*(h/dt)
            expected,_,x,y=reference(n,0.);target_rho=1+.75*(dt/h)**2*A*A*(np.cos(2*x)+np.cos(2*y))
            if variant=='continuity':
                # Derive density gradients numerically rather than copying the seed formula.
                eps=H*1e-5;dp=K*eps
                rxp=1+.75*(dt/h)**2*A*A*(np.cos(2*(x+dp))+np.cos(2*y));rxm=1+.75*(dt/h)**2*A*A*(np.cos(2*(x-dp))+np.cos(2*y))
                ryp=1+.75*(dt/h)**2*A*A*(np.cos(2*x)+np.cos(2*(y+dp)));rym=1+.75*(dt/h)**2*A*A*(np.cos(2*x)+np.cos(2*(y-dp)))
                expected[...,0]+=-NU*(rxp-rxm)/(2*eps)/target_rho;expected[...,1]+=-NU*(ryp-rym)/(2*eps)/target_rho
            dr=float(np.max(np.abs(rho-target_rho)));dv=float(np.max(np.abs(actual-expected)));max_seed_rho=max(max_seed_rho,dr);max_seed_v=max(max_seed_v,dv)
            assert dr<3e-7 and dv<1e-7
    for row in d['runs']:
        variant=row['variant'];kind=row.get('kind',row.get('backend'));name=row['name'];folder=ROOT/variant/name;r=row['report'];n=r['n'] if kind=='f64' else r['dimensions'][0];s=r['total_steps'] if kind=='f64' else r['steps'];h=H/n;dt=T/s
        assert row['status']=='completed' and row['resource_passed'] and row['initial_sha256']==d['seeds'][f'{variant}-{n}-{s}']['sha256']
        for f,hsh in row['output_sha256'].items():assert sha(folder/f)==hsh,(name,f);count+=1
        pop=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(-1,19);assert np.isfinite(pop).all()
        if kind!='f64':
            g=np.fromfile(folder/'shifted.f32',dtype='<f4').reshape(-1,19).astype('f8');assert np.array_equal(pop,g+W)
            assert np.all(np.fromfile(folder/'mask.u8',dtype='u1')==1)
        rho=pop.sum(axis=1);v=(pop@C)/rho[:,None]*(h/dt);reportedrho=np.fromfile(folder/'density.f64',dtype='<f8');reportedv=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(-1,3)
        dr=float(np.max(np.abs(rho*RHO-reportedrho)));dv=float(np.max(np.abs(v-reportedv)));max_density=max(max_density,dr);max_velocity=max(max_velocity,dv)
        assert dr<2e-12 and dv<1e-14 and np.all(reportedrho>0)
        diag=r['diagnostics'] if kind!='f64' else r;assert diag['maximum_mach']<=.15 and diag['relative_mass_drift']<=.002
        if kind=='vulkan':
            b=r['backend'];assert b['api']=='Vulkan' and b['device_type'] in ('DiscreteGpu','IntegratedGpu','VirtualGpu')
            assert row['vram_samples']>0 and row['total_vram_bytes']-row['peak_sampled_device_wide_vram_bytes']>=1024**3 and r['timing']['allocated_gpu_buffer_bytes']<=128*1024**2
            device={'name':b['name'],'vendor':b['vendor'],'device':b['device'],'driver_info':b['driver_info']}
        ref,pr,_,_=reference(n,T);grid=reportedv.reshape(n,n,n,3);pressure=(h/dt)**2/3*(reportedrho-reportedrho.mean());vn=np.linalg.norm(ref);pn=np.linalg.norm(pr)
        ve=float(np.linalg.norm(grid-ref)/vn);pe=float(np.linalg.norm(pressure-pr.reshape(-1))/pn)
        div=sum((np.roll(grid[...,j],-1,axis=2-j)-np.roll(grid[...,j],1,axis=2-j))/(2*h) for j in range(3));divnorm=float(H*np.sqrt(np.mean(div*div))/np.sqrt(np.mean(np.sum(grid*grid,axis=-1))))
        key=f'{variant}-{n}-{s}-{kind}';m=d['metrics'][key];max_metric=max(max_metric,abs(ve-m['velocity_relative_l2']),abs(pe-m['pressure_relative_l2']),abs(divnorm-m['normalized_discrete_divergence']));assert max_metric<1e-12
        data[(variant,n,s,kind)]={'v':grid,'p':pressure,'ve':ve,'pe':pe,'div':divnorm,'vn':vn,'pn':pn,'initial':row['initial_sha256']}
    parity={};analytic={}
    for variant in ['equilibrium','continuity']:
        for n,s in c['cases']:
            local={k:data[(variant,n,s,k)] for k in ['f64','cpu','vulkan']};ref=local['f64'];detail={}
            detail['cpu_gpu_velocity']=float(np.linalg.norm(local['cpu']['v']-local['vulkan']['v'])/ref['vn']);detail['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs(local['cpu']['v']-local['vulkan']['v'])))
            detail['cpu_gpu_pressure']=float(np.linalg.norm(local['cpu']['p']-local['vulkan']['p'])/ref['pn'])
            for k in ['cpu','vulkan']:
                detail[k+'_velocity_vs_f64']=float(np.linalg.norm(local[k]['v']-ref['v'])/ref['vn']);detail[k+'_pressure_vs_f64']=float(np.linalg.norm(local[k]['p']-ref['p'])/ref['pn'])
            for k,v in detail.items():assert abs(v-d['comparisons'][f'{variant}-{n}-{s}'][k])<1e-12
            assert len({x['initial'] for x in local.values()})==1
            ok=detail['cpu_gpu_velocity']<=.005 and detail['cpu_gpu_velocity_max_m_s']<=1e-4;assert bool(ok)==d['gates'][f'{variant}-{n}-{s}'];parity[f'{variant}-{n}-{s}']=bool(ok)
        for kind in ['f64','cpu','vulkan']:
            a=[data[(variant,n,s,kind)] for n,s in [(8,23),(16,91),(32,363)]];v=[x['ve'] for x in a];p=[x['pe'] for x in a]
            fine=v[-1]<=.05 and p[-1]<=.2 and a[-1]['div']<=.05;refine=v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and p[0]>p[1]>p[2]
            a=[data[(variant,16,s,kind)] for s in [91,182,364]];dv=[np.linalg.norm(a[i]['v']-a[i+1]['v'])/a[i]['vn'] for i in (0,1)]
            ok=bool(fine and refine and dv[1]<=.02 and dv[1]<=dv[0]);assert ok==d['analytical_gates'][f'{variant}-{kind}'];analytic[f'{variant}-{kind}']=ok
    return {'schema':'hemo-voxel-taylor-green-independent-audit-v1','passed':True,'script_sha256':sha(__file__),'results_sha256':sha(ROOT/'results.json'),
      'runs':30,'output_files_verified':count,'max_symbolic_equation_residual':max_symbolic,'max_initial_density_ratio_error':max_seed_rho,
      'max_initial_velocity_error_m_s':max_seed_v,'max_density_reconstruction_kg_m3':max_density,'max_velocity_reconstruction_m_s':max_velocity,
      'max_metric_discrepancy':max_metric,'device':device,'parity_gates':parity,'analytical_gates':analytic,
      'original_beltrami_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();r=audit()
    with a.output.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(r))
