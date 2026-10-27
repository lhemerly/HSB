#!/usr/bin/env python3
"""Independent checks of the centered CPU/Vulkan and f64 grid campaign."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
import benchmark_flow_f64_evolution as independent

ROOT=Path('data/direct-flow-validation/centered-vulkan-v1')
OLD=Path('data/direct-flow-validation/beltrami-v1');HELD=Path('data/direct-flow-validation/continuity-holdout-v1')
H=.004;RHO=1060.;NU=.004/1060.
C=np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
 [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
 [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]])
W=np.asarray([1/3]+[1/18]*6+[1/36]*12,dtype='f4').astype('f8')


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def audit():
    d=json.loads((ROOT/'results.json').read_text());contract=json.loads((ROOT/'contract.json').read_text())
    assert d['completed'] and len(d['runs'])==45 and sha(ROOT/'contract.json')==d['contract_sha256']
    for f,h in d['source_sha256'].items():assert sha(ROOT/'sources'/f)==h,f
    for kind,h in contract['binary_sha256'].items():assert sha(ROOT/(kind+'-executable'))==h
    assert sha(OLD/'results.json')==contract['baseline_results_sha256']['original']
    assert sha(HELD/'results.json')==contract['baseline_results_sha256']['holdout']
    assert sha(ROOT/'one-step-verification.json')==d['one_step_sha256']
    one=json.loads((ROOT/'one-step-verification.json').read_text());assert one['passed']
    inp=np.fromfile(OLD/'beltrami-16-91-cpu/initial.f32',dtype='<f4')
    f64row=next(r for r in one['runs'] if r['kind']=='f64')
    expected=independent.independent_one_step(inp,16,f64row['report']['omega_f32_widened'],'rounded').reshape(-1)
    actual=np.fromfile(ROOT/'one-step-f64/trial.f64',dtype='<f8');reference_error=float(np.max(np.abs(expected-actual)));assert reference_error<2e-14
    for kind in ['cpu','vulkan']:
        actual=np.fromfile(ROOT/f'one-step-{kind}/trial.f64',dtype='<f8')
        err=float(np.max(np.abs(expected-actual)));assert err<=2e-7
        assert abs(err-one['max_absolute_population_difference'][kind])<2e-14
    results={};maximum={'density_kg_m3':0.,'velocity_m_s':0.,'metric':0.};count=0;device={}
    for row in d['runs']:
        assert row['status']=='completed' and row['resource_passed'] and row['exit_code']==0 and not row['timed_out']
        name=row['name'];folder=ROOT/name;r=row['report'];kind=row['kind'];n=r['n'];steps=r['total_steps'];t=r['duration_s'];h=r['spacing_m'];dt=r['timestep_s']
        for f,digest in row['output_sha256'].items():assert sha(folder/f)==digest,(name,f);count+=1
        base=OLD if name.startswith('original-') else HELD
        case='beltrami' if base==OLD else ('holdout-control' if 'holdout-control' in name else 'holdout-continuity')
        source=base/f'{case}-{n}-{steps}-cpu/initial.f32';assert sha(source)==row['initial_sha256']
        f=np.fromfile(folder/'trial.f64',dtype='<f8').reshape(-1,19);assert np.isfinite(f).all()
        if kind!='f64':
            g=np.fromfile(folder/'shifted.f32',dtype='<f4').reshape(-1,19).astype('f8');assert np.array_equal(g+W,f)
        rho=f.sum(axis=1);momentum=f@C;v=(momentum/rho[:,None])*(h/dt)
        storedrho=np.fromfile(folder/'density.f64',dtype='<f8');storedv=np.fromfile(folder/'velocity.f64',dtype='<f8').reshape(-1,3)
        dr=float(np.max(np.abs(rho*RHO-storedrho)));dv=float(np.max(np.abs(v-storedv)))
        maximum['density_kg_m3']=max(maximum['density_kg_m3'],dr);maximum['velocity_m_s']=max(maximum['velocity_m_s'],dv)
        assert dr<2e-12 and dv<1e-14 and np.all(storedrho>0)
        assert r['maximum_mach']<=.15 and r['relative_mass_drift']<=.002
        if kind=='vulkan':
            b=r['backend'];assert b['api']=='Vulkan' and b['device_type'] in ('DiscreteGpu','IntegratedGpu','VirtualGpu')
            assert row['vram_samples']>0 and row['total_vram_bytes']-row['peak_sampled_device_wide_vram_bytes']>=1024**3
            assert r['timing']['allocated_gpu_buffer_bytes']<=128*1024**2
            device={'name':b['name'],'vendor':b['vendor'],'device':b['device'],'driver_info':b['driver_info']}
        amp=.005 if base==OLD else .006;phase=(np.arange(n)+.5)*2*np.pi/n;z,y,x=np.meshgrid(phase,phase,phase,indexing='ij')
        ref=amp*np.exp(-NU*(2*np.pi/H)**2*t)*np.stack((np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)),axis=-1).reshape(-1,3)
        v2=np.sum(ref*ref,axis=-1);pref=-RHO/2*(v2-v2.mean());p=(h/dt)**2/3*(storedrho-storedrho.mean())
        pn=np.linalg.norm(pref);vn=np.linalg.norm(ref);ve=float(np.linalg.norm(storedv-ref)/vn);pe=float(np.linalg.norm(p-pref)/pn)
        original=d['metrics'][name];maximum['metric']=max(maximum['metric'],abs(pe-original['pressure_relative_l2']),abs(ve-original['velocity_relative_l2']))
        assert maximum['metric']<1e-12
        results[name]={'pressure':p,'velocity':storedv,'pn':pn,'vn':vn,'pe':pe,'ve':ve,'initial':row['initial_sha256']}
    audit_gates={};fixed_time={}
    for camp,case,n,s,t in contract['cases']:
        prefix=f'{camp}-{case}-{n}-{s}';names={kind:prefix+'-'+kind for kind in ['f64','cpu','vulkan']};r={k:results[v] for k,v in names.items()};a=r['f64']
        detail={}
        for kind in ['cpu','vulkan']:
            detail[kind+'_pressure_vs_f64']=float(np.linalg.norm(r[kind]['pressure']-a['pressure'])/a['pn'])
            detail[kind+'_velocity_vs_f64']=float(np.linalg.norm(r[kind]['velocity']-a['velocity'])/a['vn'])
        detail['cpu_gpu_pressure']=float(np.linalg.norm(r['cpu']['pressure']-r['vulkan']['pressure'])/a['pn'])
        detail['cpu_gpu_velocity']=float(np.linalg.norm(r['cpu']['velocity']-r['vulkan']['velocity'])/a['vn'])
        detail['cpu_gpu_velocity_max_m_s']=float(np.max(np.abs(r['cpu']['velocity']-r['vulkan']['velocity'])))
        assert len({r[k]['initial'] for k in r})==1
        expected=d['comparisons'][prefix]
        for key,value in detail.items():assert abs(value-expected[key])<1e-12,(prefix,key)
        ok=all(detail[k+'_pressure_vs_f64']<=.01 and detail[k+'_velocity_vs_f64']<=.005 for k in ['cpu','vulkan']) and detail['cpu_gpu_pressure']<=.005 and detail['cpu_gpu_velocity']<=.005 and detail['cpu_gpu_velocity_max_m_s']<=1e-4
        assert bool(ok)==d['gates'][prefix];audit_gates[prefix]=bool(ok)
    for camp,case,n,base in [('original','beltrami',16,91),('holdout','holdout-control',24,164),('holdout','holdout-continuity',24,164)]:
        for kind in ['f64','cpu','vulkan']:
            names=[f'{camp}-{case}-{n}-{base*k}-{kind}' for k in (1,2,4)]
            arrays=[results[name]['pressure'] for name in names];pn=results[names[0]]['pn']
            fixed_time[f'{camp}-{case}-{kind}']=[float(np.linalg.norm(arrays[i]-arrays[i+1])/pn) for i in (0,1)]
    assert all(audit_gates.values())==d['precision_parity_passed']
    assert all(not d['refinement']['original-beltrami-'+k]['pressure_monotone'] for k in ['f64','cpu','vulkan'])
    return {'schema':'hemo-centered-vulkan-independent-audit-v1','passed':True,'script_sha256':sha(__file__),
      'results_sha256':sha(ROOT/'results.json'),'runs':45,'case_gates':audit_gates,'output_files_verified':count,
      'max_reconstruction_discrepancy':maximum,'one_step_independent_f64_max_abs':reference_error,'device':device,
      'fixed_grid_pressure_differences':fixed_time,'original_pressure_nonmonotone_all_backends':True,
      'original_frozen_benchmark_failed':True,'general_3d_acceptance':False,'clinical_acceptance':False}

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args();r=audit()
    with a.output.open('x') as f:json.dump(r,f,indent=2);f.write('\n')
    print(json.dumps(r))
