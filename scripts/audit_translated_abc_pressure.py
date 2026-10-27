#!/usr/bin/env python3
"""Independently audit saved states and analytical pressure challenge metrics."""
import json, math, time
from pathlib import Path
import numpy as np
from audit_direct_flow_benchmark import C, sha
from periodic_velocity_pressure import recover
from direct_mixed_velocity_pressure import direct12

ROOT=Path('data/direct-flow-validation/translated-abc-pressure-v2'); H=.004; RHO=1060.; NU=.004/RHO; T=.04

def analytic(n,t):
    k=2*np.pi/H; q=(np.arange(n)+.5)*H/n; z,y,x=np.meshgrid(q,q,q,indexing='ij')
    x=k*(x-.003*t); y=k*(y+.002*t); z=k*(z-.001*t); d=np.exp(-NU*k*k*t)
    b=np.empty((n,n,n,3)); b[...,0]=d*(.003*np.sin(z)+.005*np.cos(y)); b[...,1]=d*(.004*np.sin(x)+.003*np.cos(z)); b[...,2]=d*(.005*np.sin(y)+.004*np.cos(x))
    e=np.einsum('...i,...i->...',b,b); return b+np.array([.003,-.002,.001]),-.5*RHO*(e-e.mean())
def norm(x,y): return float(np.linalg.norm(x)/np.linalg.norm(y))
def close(a,b): np.testing.assert_allclose(a,b,rtol=2e-11,atol=1e-13)
def main():
    start=time.monotonic(); result=json.loads((ROOT/'results.json').read_text()); contract=json.loads((ROOT/'contract.json').read_text())
    assert sha(ROOT/'results.json')==sha('docs/evidence/translated-abc-pressure-results.json') and sha(ROOT/'contract.json')==result['contract_sha256']
    assert sha('docs/translated-abc-pressure-plan.md')==result['plan_sha256']==contract['plan_sha256'] and sha(ROOT/'translated_abc_pressure')==result['binary_sha256']
    source_drift=[]
    for p,h in result['source_sha256'].items():
        assert sha(ROOT/'sources'/p)==h
        if sha(p)!=h:
            descriptions={
                'crates/hemo-solver-3d/examples/translated_abc_pressure.rs':'post-run clippy formatting of stdout',
                'crates/hemo-solver-3d/src/periodic_pressure.rs':'post-run translation-invariance precision correction',
                'crates/hemo-solver-3d/tests/periodic_pressure.rs':'post-run translation-invariance tests',
            }
            assert p in descriptions, ('unexpected source drift',p)
            if p.endswith('examples/translated_abc_pressure.rs'):
                before=(ROOT/'sources'/p).read_text(); after=Path(p).read_text()
                assert before.replace('println!("{}", result);','println!("{result}");')==after
            source_drift.append({'path':p,'change':descriptions[p],'frozen_sha256':h,'current_sha256':sha(p)})
    assert len(result['runs'])==10 and all(r['status']=='completed' for r in result['runs'])
    independent={}; pressure={}; velocity={}; rows={r['name']:r for r in result['runs']}; reconstructed={}; direct={}
    for name,row in rows.items():
        path=ROOT/name; r=row['report']; n=r['dimensions'][0]; assert json.loads((path/'report.json').read_text())==r
        for f,h in row['output_sha256'].items(): assert sha(path/f)==h
        assert row['exit_code']==0 and not row['timed_out'] and row['wall_seconds']<=120 and row['maximum_rss_kib']<=2*1024*1024
        assert all(row['resource_gates'].values())
        if name.endswith('vulkan'):
            assert r['backend']['api']=='Vulkan' and r['backend']['device_type']=='DiscreteGpu' and r['backend']['vendor']==0x1002 and r['backend']['device']==0x73ff
            assert row['vram_samples']>0 and row['total_vram_bytes']-row['peak_sampled_device_wide_vram_bytes']>=1024**3 and r['timing']['allocated_gpu_buffer_bytes']<=128*1024*1024
        else: assert r['backend']['kind']=='CPU'
        moment_errors=[]
        for prefix,pop in [('initial_','initial.f32'),('','trial.f32')]:
            f=np.fromfile(path/pop,'<f4').reshape(-1,19).astype(np.float64); assert f.shape==(n**3,19) and np.isfinite(f).all()
            rho=f.sum(axis=1); v=f@C/rho[:,None]*r['spacing_m']/r['timestep_s']; savedv=np.fromfile(path/(prefix+'velocity.f64'),'<f8').reshape(-1,3); savedrho=np.fromfile(path/(prefix+'density.f64'),'<f8')
            dv=float(np.max(abs(v-savedv))); dr=float(np.max(abs(rho*RHO-savedrho))); assert dv<=1e-6 and dr<=.001 and np.all(savedrho>0)
            moment_errors.append({'velocity_max_abs_m_s':dv,'density_max_abs_kg_m3':dr})
        v=np.fromfile(path/'velocity.f64','<f8').reshape(n,n,n,3); dens=np.fromfile(path/'density.f64','<f8').reshape(n,n,n); p=np.fromfile(path/'pressure.f64','<f8').reshape(n,n,n); proj=np.fromfile(path/'projected_velocity.f64','<f8').reshape(n,n,n,3)
        assert all(np.isfinite(a).all() for a in [v,dens,p,proj]); u,ref=analytic(n,T); eos=(r['spacing_m']/r['timestep_s'])**2/3*(dens-dens.mean())
        errs=[norm(v-u,u),norm(p-ref,ref),norm(eos-ref,ref)]; m=result['metrics'][name]
        for a,key in zip(errs,['velocity_relative_error','derived_pressure_relative_error','lattice_pressure_relative_error']): close(a,m[key])
        rec=recover(v,H,RHO); ep=norm(rec['pressure']-p,ref); ev=norm(rec['velocity']-proj,v); assert ep<1e-9 and ev<1e-9
        assert rec['pressure_residual']<=1e-10 and rec['divergence_normalized']<=1e-10 and rec['relative_velocity_change']<=.01
        assert r['diagnostics']['maximum_mach']<=.15 and r['diagnostics']['relative_mass_drift']<=.002
        if n==12:
            dp,pp=direct12(v); de=norm(pp-p,ref); dve=norm(dp-proj,v); assert de<1e-9 and dve<1e-9; direct[name]={'pressure_difference_normalized':de,'velocity_difference_normalized':dve}
        independent[name]={'velocity_error':errs[0],'derived_pressure_error':errs[1],'lattice_pressure_error':errs[2],'moments':moment_errors}
        reconstructed[name]={'pressure_difference_normalized':ep,'velocity_difference_normalized':ev}; pressure[name]=p;velocity[name]=v
    gates={}
    for backend in ['cpu','vulkan']:
        names=[f'translated-abc-{n}-{math.ceil(T*NU/((H/n)**2/30))}-{backend}' for n in [12,24,48]]
        v=[independent[x]['velocity_error'] for x in names]; p=[independent[x]['derived_pressure_error'] for x in names]
        gates[backend+'_spatial_velocity']=v[0]>v[1]>v[2] and v[2]<=.01; gates[backend+'_spatial_pressure']=p[0]>p[1]>p[2] and p[2]<=.05
        ns=math.ceil(T*NU/((H/24)**2/30)); names=[f'translated-abc-24-{ns*k}-{backend}' for k in [1,2,4]]; ref=analytic(24,T)[1]
        d1=norm(pressure[names[0]]-pressure[names[1]],ref); d2=norm(pressure[names[1]]-pressure[names[2]],ref)
        close(d1,result['comparisons'][backend+'_time']['derived_nominal_to_2x']); close(d2,result['comparisons'][backend+'_time']['derived_2x_to_4x']); gates[backend+'_time_sensitivity']=d2<=.02 and d2<=d1
    for name,row in rows.items():
        if not name.endswith('-cpu'):continue
        peer=name[:-3]+'vulkan'; ref=analytic(row['report']['dimensions'][0],T)[1]; dv=norm(velocity[name]-velocity[peer],velocity[name]); dp=norm(pressure[name]-pressure[peer],ref); same=row['output_sha256']['initial.f32']==rows[peer]['output_sha256']['initial.f32']
        g='parity_'+name; gates[g]=same and dv<=.005 and dp<=.005; close(dv,result['comparisons'][g]['velocity_relative_difference']); close(dp,result['comparisons'][g]['derived_pressure_difference_normalized'])
    for k,v in gates.items(): assert result['gates'][k]==v
    assert result['passed_all_declared_gates']==all(result['gates'].values()) and result['failed_gates']==[k for k,v in result['gates'].items() if not v]
    output={'schema':'translated-abc-audit-v1','result_sha256':sha(ROOT/'results.json'),'audit_passed':True,'benchmark_passed':result['passed_all_declared_gates'],'failed_benchmark_gates':result['failed_gates'],'independent_metrics':independent,'numpy_reconstruction':reconstructed,'direct_dft_12':direct,'independently_recomputed_gates':gates,'audit_seconds':time.monotonic()-start,'post_run_source_drift':source_drift,'clinical_acceptance':False}
    path=Path('docs/evidence/translated-abc-pressure-audit-v5.json')
    with path.open('x') as f: json.dump(output,f,indent=2,allow_nan=False); f.write('\n')
    print(json.dumps({'audit_passed':True,'benchmark_passed':output['benchmark_passed'],'seconds':output['audit_seconds'],'direct':direct}))
if __name__=='__main__': main()
