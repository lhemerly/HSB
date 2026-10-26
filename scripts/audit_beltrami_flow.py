#!/usr/bin/env python3
"""Independently reproduce the Beltrami pressure-refinement failure.

This audit checks the exact continuum identities and raw lattice state; passing
the audit means the observed benchmark outcome is reproduced, not accepted.
"""
import argparse
import hashlib
import json
from pathlib import Path
import shutil
import time

import numpy as np
from audit_direct_flow_benchmark import C

H, RHO, NU, A = .004, 1060., .004/1060., .005


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def exact(n,t):
    angle=(np.arange(n)+.5)*2*np.pi/n
    z,y,x=np.meshgrid(angle,angle,angle,indexing='ij')
    scale=A*np.exp(-NU*(2*np.pi/H)**2*t); k=2*np.pi/H
    u=scale*np.stack([np.sin(z)+np.cos(y),np.sin(x)+np.cos(z),np.sin(y)+np.cos(x)],axis=-1)
    j=np.zeros((n,n,n,3,3))
    j[...,0,1]=-scale*k*np.sin(y);j[...,0,2]=scale*k*np.cos(z)
    j[...,1,0]=scale*k*np.cos(x);j[...,1,2]=-scale*k*np.sin(z)
    j[...,2,0]=-scale*k*np.sin(x);j[...,2,1]=scale*k*np.cos(y)
    convection=np.einsum('...ij,...j->...i',j,u)
    gradient_energy=np.einsum('...ji,...j->...i',j,u)
    assert np.max(np.abs(convection-gradient_energy)) < 2e-16
    assert np.max(np.abs(np.trace(j,axis1=-2,axis2=-1))) == 0
    curl=np.stack([j[...,2,1]-j[...,1,2],j[...,0,2]-j[...,2,0],j[...,1,0]-j[...,0,1]],axis=-1)
    np.testing.assert_allclose(curl,k*u,rtol=3e-15,atol=3e-15)
    energy=np.sum(u*u,axis=-1)
    pressure=-.5*RHO*(energy-np.mean(energy))
    return u,pressure,float(np.sqrt(np.mean(np.sum(convection*convection,axis=-1))))


def audit(root,out):
    out.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    paths=[Path(__file__).resolve().relative_to(Path.cwd().resolve()),Path('scripts/audit_direct_flow_benchmark.py')]
    source={str(p):sha(p) for p in paths}
    for p in paths:
        target=out/'sources'/p;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,target)
    result_path=root/'results.json';result=json.loads(result_path.read_text());contract=json.loads((root/'contract.json').read_text())
    result_hash=sha(result_path);assert sha(root/'contract.json')==result['contract_sha256']
    assert result['source_sha256']==contract['source_sha256']
    for p,h in result['source_sha256'].items():assert sha(root/'sources'/p)==h
    assert sha(root/'direct_flow_benchmark')==result['binary_sha256']==contract['binary_sha256']
    binding=contract.get('binary_source_binding')
    if binding is not None:
        assert sha(binding['contract_path'])==binding['contract_sha256']
        assert binding['binary_sha256']==result['binary_sha256']
        assert all(sha(Path(binding['source_snapshot_root'])/p)==h for p,h in binding['source_sha256'].items())
    assert not result['passed_all_declared_gates']
    assert set(result['failed_gates'])=={'cpu_velocity_pressure_refinement','vulkan_velocity_pressure_refinement'}
    assert not result['clinical_acceptance'] and not result['general_3d_flow_acceptance'] and not result['upload_or_publication']
    old=Path('data/direct-flow-validation/campaign-v2');old_audit=Path('data/direct-flow-validation/audit-v1/audit.json')
    assert sha(old/'results.json')==contract['previous_results_sha256']
    assert sha(old_audit)==contract['previous_audit_sha256'] and json.loads(old_audit.read_text())['passed']
    checks=['source_and_both_frozen_plan_result_bindings','original_benchmark_audit_remains_passing']
    rows={};metrics={};identities=None
    assert len(result['runs'])==len(contract['commands'])==12
    for row,cmd in zip(result['runs'],contract['commands'],strict=True):
        case,n,steps,backend=cmd; name=f'{case}-{n}-{steps}-{backend}';path=root/name
        assert row['name']==name and row['status']=='completed' and row['exit_code']==0
        assert not row['timed_out'] and all(row['resource_gates'].values())
        report=json.loads((path/'report.json').read_text());assert row['report']==report
        assert report['dimensions']==[n,n,n] and report['steps']==steps and report['case']==case
        assert report['density_kg_m3']==RHO and report['dynamic_viscosity_pa_s']==.004
        assert report['status']=='numerical_trial_committed' and not report['benchmark_gates_evaluated']
        assert sha(root/(name+'.stdout'))==row['stdout_sha256'] and sha(root/(name+'.stderr'))==row['stderr_sha256']
        for file,h in row['output_sha256'].items():assert sha(path/file)==h
        assert row['maximum_rss_kib']<=2*1024*1024 and row['wall_seconds']<=120
        if backend=='vulkan':
            assert report['backend']['api']=='Vulkan' and report['backend']['device_type']=='DiscreteGpu'
            assert report['backend']['vendor']==0x1002 and report['backend']['device']==0x73ff
            assert row['vram_samples']>0 and row['total_vram_bytes']-row['peak_sampled_device_wide_vram_bytes']>=1024**3
        initial=np.fromfile(path/'initial.f32',dtype='<f4').reshape(-1,19).astype(np.float64)
        f=np.fromfile(path/'trial.f32',dtype='<f4').reshape(-1,19).astype(np.float64)
        assert len(f)==n**3 and np.isfinite(f).all()
        rho=f.sum(axis=1);velocity=f@C/rho[:,None]
        force=float(np.float32(report['acceleration_x_m_s2']*report['timestep_s']**2/report['spacing_m']))
        velocity[:,0]+=.5*force;velocity*=report['spacing_m']/report['timestep_s']
        stored_v=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        stored_rho=np.fromfile(path/'density.f64',dtype='<f8').reshape(n,n,n)
        np.testing.assert_allclose(velocity.reshape(n,n,n,3),stored_v,rtol=0,atol=1e-6)
        np.testing.assert_allclose(rho.reshape(n,n,n)*RHO,stored_rho,rtol=0,atol=.001)
        drift=abs(rho.sum()/initial.sum()-1)
        assert drift<.002 and abs(drift-report['diagnostics']['relative_mass_drift'])<1e-6
        assert report['diagnostics']['maximum_mach']<=.15
        if case=='beltrami':
            u,p,nonlinear=exact(n,.05);identities=nonlinear;assert nonlinear>0
            cs2=(report['spacing_m']/report['timestep_s'])**2/3
            p_stored=cs2*(stored_rho-stored_rho.mean())
            p_f64=cs2*(rho.reshape(n,n,n)*RHO-(rho*RHO).mean())
            reference_norm=np.linalg.norm(p)
            err=float(np.linalg.norm(p_stored-p)/reference_norm)
            err_f64=float(np.linalg.norm(p_f64-p)/reference_norm)
            alpha=float(np.sum(p_stored*p)/np.sum(p*p))
            orthogonal=float(np.linalg.norm(p_stored-alpha*p)/reference_norm)
            velocity_err=float(np.linalg.norm(stored_v-u)/np.linalg.norm(u))
            np.testing.assert_allclose(err,result['metrics'][name]['relative_pressure_l2'],rtol=2e-12,atol=1e-14)
            np.testing.assert_allclose(velocity_err,result['metrics'][name]['velocity_relative_l2'],rtol=2e-12,atol=1e-14)
            assert abs(err-err_f64)<.01
            metrics[name]={'velocity_relative_l2':velocity_err,'relative_pressure_l2':err,
                'relative_pressure_l2_reconstructed_f64':err_f64,'pressure_projection_multiplier':alpha,
                'pressure_orthogonal_residual_relative_l2':orthogonal,'mass_drift':drift,
                'raw_to_report_density_max_error_kg_m3':float(np.max(np.abs(rho.reshape(n,n,n)*RHO-stored_rho)))}
        rows[name]=row
    checks+=['all_12_runs_resources_hashes_and_hardware_identity','raw_lattice_si_velocity_density_mass',
             'exact_3d_divergence_beltrami_and_nonlinear_momentum_identities','pressure_gauge_and_eos_conversion']
    nominal={n:int(np.ceil(.05*NU/((H/n)**2/30))) for n in [8,16,32]}
    for backend in ['cpu','vulkan']:
        names=[f'beltrami-{n}-{nominal[n]}-{backend}' for n in [8,16,32]]
        v=[metrics[x]['velocity_relative_l2'] for x in names];p=[metrics[x]['relative_pressure_l2'] for x in names]
        assert v[0]>v[1]>v[2] and v[0]/v[1]>=1.25 and v[1]/v[2]>=1.25 and v[2]<=.05
        assert p[2]<=.20 and p[1]>p[0] and p[2]<p[1]
        assert not result['gates'][backend+'_velocity_pressure_refinement']
        assert result['gates'][backend+'_fine_velocity_pressure_divergence']
        oldname='channel-16-363-'+backend
        claimed=result['comparisons']['original_channel_replay_'+backend]['bytewise_equal']
        for file in ['initial.f32','trial.f32','velocity.f64','density.f64']:
            assert (sha(old/oldname/file)==sha(root/oldname/file)) == claimed[file]
    checks+=['independent_velocity_convergence_and_nonmonotone_pressure_failure',
             'channel_replay_integrity_reported_on_both_backends']
    assert sha(result_path)==result_hash and all(sha(p)==h for p,h in source.items())
    record={'schema':'hemo-beltrami-independent-audit-v1','audit_passed':True,'benchmark_passed':False,
        'failed_gates':result['failed_gates'],'checks':checks,'results_sha256':result_hash,'source_sha256':source,
        'metrics':metrics,'analytical_nonlinear_acceleration_rms_m_s2':identities,
        'pressure_projection_note':'Projection describes whether the pressure error follows the reference spatial pattern; it does not establish the cause of the error.',
        'clinical_acceptance':False,'general_3d_flow_acceptance':False,'upload_or_publication':False,
        'wall_seconds':time.monotonic()-start}
    with (out/'audit.json').open('x') as f:json.dump(record,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'audit_passed':True,'benchmark_passed':False,'checks':len(checks),'wall_seconds':record['wall_seconds']}))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();audit(args.root,args.output)
