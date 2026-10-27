#!/usr/bin/env python3
"""Run the frozen translating ABC synthetic pressure challenge."""
import json, math, os, platform, shutil, time
from pathlib import Path
import numpy as np
import benchmark_direct_flow as common
from translated_abc_reference import H, RHO, NU, T, field, identities
from direct_mixed_velocity_pressure import direct12

PLAN=Path('docs/translated-abc-pressure-plan.md')
PLAN_SHA='b68f3f3223dfe9f7af65c9b3c2362ca573332f71a1a344841884d040002df065'
OUT=Path('data/direct-flow-validation/translated-abc-pressure-v2')
BINARY=Path('target/release/examples/translated_abc_pressure')

def rel(x,y): return float(np.linalg.norm(x)/np.linalg.norm(y))
def metrics(out,row):
    n=row['report']['dimensions'][0]; path=out/row['name']; r=row['report']; dt=r['timestep_s']; h=r['spacing_m']
    v=np.fromfile(path/'velocity.f64','<f8').reshape(n,n,n,3); rho=np.fromfile(path/'density.f64','<f8').reshape(n,n,n)
    p=np.fromfile(path/'pressure.f64','<f8').reshape(n,n,n); proj=np.fromfile(path/'projected_velocity.f64','<f8').reshape(n,n,n,3)
    populations=np.fromfile(path/'trial.f32','<f4').reshape(n,n,n,19)
    exact,exactp,_,_=field(n,T); eos=(h/dt)**2/3*(rho-rho.mean()); d=r['diagnostics']; pd=r['pressure_diagnostic']
    return {'finite_fields':bool(all(np.isfinite(a).all() for a in [v,rho,p,proj,populations])), 'positive_density':bool(np.all(rho>0)),
      'velocity_relative_error':rel(v-exact,exact),'derived_pressure_relative_error':rel(p-exactp,exactp),
      'lattice_pressure_relative_error':rel(eos-exactp,exactp),'maximum_mach':d['maximum_mach'],'relative_mass_drift':d['relative_mass_drift'],
      'poisson_residual':pd['poisson_residual'],'projected_divergence':pd['divergence'],'projection_change':pd['velocity_change']}

def analyse(out,runs):
    rows={r['name']:r for r in runs}; m={r['name']:metrics(out,r) for r in runs if r['status']=='completed'}; gates={}; comparisons={}
    gates['all_runs_completed']=len(runs)==10 and all(r['status']=='completed' for r in runs)
    gates['resource_limits']=len(runs)==10 and all(bool(r.get('resource_gates')) and all(r['resource_gates'].values()) for r in runs)
    gates['finite_mass_mach_and_diagnostic']=gates['all_runs_completed'] and all(x['finite_fields'] and x['positive_density'] and x['maximum_mach']<=.15 and x['relative_mass_drift']<=.002 and x['poisson_residual']<=1e-10 and x['projected_divergence']<=1e-10 and x['projection_change']<=.01 for x in m.values())
    gates['backend_identity']=gates['all_runs_completed'] and all((r['report']['backend']['kind']=='CPU' if r['name'].endswith('-cpu') else r['report']['backend']['kind']=='hardware GPU' and r['report']['backend']['api']=='Vulkan' and r['report']['backend']['device_type'] in ['DiscreteGpu','IntegratedGpu','VirtualGpu']) for r in runs)
    for backend in ['cpu','vulkan']:
        names=[f'translated-abc-{n}-{math.ceil(T*NU/((H/n)**2/30))}-{backend}' for n in [12,24,48]]
        if all(x in m for x in names):
            ve=[m[x]['velocity_relative_error'] for x in names]; pe=[m[x]['derived_pressure_relative_error'] for x in names]
            comparisons[backend+'_spatial']={'velocity_errors':ve,'derived_pressure_errors':pe,'lattice_pressure_errors':[m[x]['lattice_pressure_relative_error'] for x in names]}
            gates[backend+'_spatial_velocity']=ve[0]>ve[1]>ve[2] and ve[2]<=.01
            gates[backend+'_spatial_pressure']=pe[0]>pe[1]>pe[2] and pe[2]<=.05
        else: gates[backend+'_spatial_velocity']=gates[backend+'_spatial_pressure']=False
        ns=math.ceil(T*NU/((H/24)**2/30)); names=[f'translated-abc-24-{ns*k}-{backend}' for k in [1,2,4]]
        if all(x in m for x in names):
            p=[np.fromfile(out/x/'pressure.f64','<f8') for x in names]; exactp=field(24,T)[1].ravel()
            d1=rel(p[0]-p[1],exactp); d2=rel(p[1]-p[2],exactp)
            eos=[]
            for x in names:
                r=rows[x]['report']; rho=np.fromfile(out/x/'density.f64','<f8'); eos.append((r['spacing_m']/r['timestep_s'])**2/3*(rho-rho.mean()))
            comparisons[backend+'_time']={'derived_nominal_to_2x':d1,'derived_2x_to_4x':d2,'lattice_nominal_to_2x':rel(eos[0]-eos[1],exactp),'lattice_2x_to_4x':rel(eos[1]-eos[2],exactp)}
            gates[backend+'_time_sensitivity']=d2<=.02 and d2<=d1
        else: gates[backend+'_time_sensitivity']=False
    for row in runs:
        if not row['name'].endswith('-cpu'):continue
        a=row['name']; b=a[:-3]+'vulkan'; gate='parity_'+a
        if a not in m or b not in m: gates[gate]=False;continue
        va=np.fromfile(out/a/'velocity.f64','<f8'); vb=np.fromfile(out/b/'velocity.f64','<f8'); pa=np.fromfile(out/a/'pressure.f64','<f8'); pb=np.fromfile(out/b/'pressure.f64','<f8'); n=row['report']['dimensions'][0]
        same=row['output_sha256']['initial.f32']==rows[b]['output_sha256']['initial.f32']; dv=rel(va-vb,va); dp=rel(pa-pb,field(n,T)[1])
        comparisons[gate]={'same_initial_bits':same,'velocity_relative_difference':dv,'derived_pressure_difference_normalized':dp}; gates[gate]=same and dv<=.005 and dp<=.005
    return m,comparisons,gates

def main():
    assert common.sha(PLAN)==PLAN_SHA
    OUT.mkdir(parents=True,exist_ok=False); start=time.monotonic()
    paths=[PLAN,Path('Cargo.toml'),Path('Cargo.lock'),Path(__file__).resolve().relative_to(Path.cwd().resolve()),Path('scripts/benchmark_direct_flow.py'),Path('scripts/translated_abc_reference.py'),Path('scripts/periodic_velocity_pressure.py'),Path('scripts/direct_mixed_velocity_pressure.py')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    sources={str(p):common.sha(p) for p in sorted(paths)}
    for p in paths:
        dest=OUT/'sources'/p; dest.parent.mkdir(parents=True,exist_ok=True); shutil.copyfile(p,dest)
    exe=OUT/'translated_abc_pressure'; shutil.copy2(BINARY,exe); binary_hash=common.sha(exe)
    checks=[identities(n,t) for n in [12,24,48] for t in [0.,T]]
    for x in checks:
        assert x['maximum_divergence_s_inv']<=1e-10 and x['maximum_curl_mismatch_s_inv']<=1e-10 and x['maximum_momentum_residual_m_s2']<=1e-12 and x['analytical_pressure_reconstruction_relative_error']<=1e-10 and x['poisson_residual']<=1e-10 and x['projected_divergence']<=1e-10 and x['projection_change']<=1e-10
    direct=[]
    for t in [0.,T]:
        v,p,_,_=field(12,t); pv,pp=direct12(v); direct.append({'time_s':t,'velocity_relative_error':rel(pv-v,v),'pressure_relative_error':rel(pp-p,p)})
    assert all(x['velocity_relative_error']<=1e-10 and x['pressure_relative_error']<=1e-10 for x in direct)
    cases=[(n,math.ceil(T*NU/((H/n)**2/30))) for n in [12,24,48]]; ns=cases[1][1]; cases += [(24,2*ns),(24,4*ns)]
    commands=[['translated-abc',n,s,b] for n,s in cases for b in ['cpu','vulkan']]
    card=common.card_counters()
    common.save(OUT/'contract.json',{'schema':'translated-abc-contract-v1','plan_sha256':PLAN_SHA,'source_sha256':sources,'binary_sha256':binary_hash,'reference_checks':checks,'direct_dft_reference_checks':direct,'commands':commands,'python':platform.python_version(),'numpy':np.__version__,'gpu_sysfs_device':str(card) if card else None,'max_run_seconds':common.RUN_LIMIT_S,'max_campaign_seconds':common.CAMPAIGN_LIMIT_S,'max_output_bytes':common.DISK_LIMIT,'started_unix_ns':time.time_ns(),'source_snapshot_is_partial_dependency_closure':True,'clinical_acceptance':False})
    print(json.dumps({'event':'reference_checks_passed','commands':commands}),flush=True)
    runs=[]
    for case,n,s,b in commands:
        if time.monotonic()-start>common.CAMPAIGN_LIMIT_S or common.disk_bytes(OUT)>common.DISK_LIMIT: break
        runs.append(common.run_one(OUT,exe,case,n,s,b,card,start))
    m,c,g=analyse(OUT,runs); g['campaign_limits']=time.monotonic()-start<=common.CAMPAIGN_LIMIT_S and common.disk_bytes(OUT)<=common.DISK_LIMIT
    assert all(common.sha(p)==h and common.sha(OUT/'sources'/p)==h for p,h in sources.items()) and common.sha(exe)==binary_hash
    result={'schema':'translated-abc-results-v1','plan_sha256':PLAN_SHA,'contract_sha256':common.sha(OUT/'contract.json'),'source_sha256':sources,'binary_sha256':binary_hash,'runs':runs,'metrics':m,'comparisons':c,'gates':g,'passed_all_declared_gates':all(g.values()),'failed_gates':[k for k,v in g.items() if not v], 'wall_seconds':time.monotonic()-start,'output_bytes_before_results':common.disk_bytes(OUT),'clinical_acceptance':False,'general_3d_flow_acceptance':False,'patient_data_loaded':False}
    common.save(OUT/'results.json',result)
    evidence=Path('docs/evidence/translated-abc-pressure-results.json'); evidence.parent.mkdir(parents=True,exist_ok=True)
    with evidence.open('xb') as f: f.write((OUT/'results.json').read_bytes())
    print(json.dumps({'event':'complete','passed':result['passed_all_declared_gates'],'failed_gates':result['failed_gates'],'wall_seconds':result['wall_seconds']}),flush=True)
    return 0 if result['passed_all_declared_gates'] else 2
if __name__=='__main__': raise SystemExit(main())
