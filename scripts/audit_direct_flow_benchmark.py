#!/usr/bin/env python3
"""Independent raw-state audit of the frozen synthetic D3Q19 benchmark."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import shutil
import time

import numpy as np

H, RHO, MU = .004, 1060., .004
NU = MU/RHO
C = np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
              [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
              [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]], dtype=np.int32)
OPPOSITE = [0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
WEIGHTS = np.array([1/3]+[1/18]*6+[1/36]*12,dtype=np.float32).astype(np.float64)


def sha(path):
    with Path(path).open('rb') as f: return hashlib.file_digest(f,'sha256').hexdigest()


def exact(case,n,t):
    centers = (np.arange(n)+.5)*H/n
    result = np.zeros((n,n,n,3)); flow = None
    if case == 'channel':
        odd = np.arange(1,40,2,dtype=np.float64)
        decay = np.exp(-NU*(odd*np.pi/H)**2*t)
        stationary = (100/RHO)*centers*(H-centers)/(2*NU)
        transient = 4*(100/RHO)*H**2/(NU*np.pi**3)*np.sum(
            decay[:,None]*np.sin(odd[:,None]*np.pi*centers/H)/odd[:,None]**3,axis=0)
        result[...,0] = (stationary-transient)[None,:,None]
        flow = H**2*((100/RHO)*H**2/(12*NU)-8*(100/RHO)*H**2/(NU*np.pi**4)*np.sum(decay/odd**4))
    elif case == 'shear':
        k = 2*np.pi/H
        yz = np.sin(k*centers[:,None])*np.sin(k*centers[None,:])
        result[...,0] = .01*np.exp(-2*NU*k*k*t)*yz[:,:,None]
    return result, flow


def scalar_one_step(initial,report):
    n = report['dimensions'][0]; old = initial.reshape(n,n,n,19).astype(np.float64)
    result = np.empty_like(old)
    omega = float(np.float32(1/report['relaxation_time']))
    force_x = float(np.float32(report['acceleration_x_m_s2']*report['timestep_s']**2/report['spacing_m']))
    for z in range(n):
        for y in range(n):
            for x in range(n):
                f = []
                for q,(cx,cy,cz) in enumerate(C):
                    sy = y-int(cy)
                    if report['wall_y'] and not 0 <= sy < n:
                        f.append(old[z,y,x,OPPOSITE[q]])
                    else:
                        f.append(old[(z-int(cz))%n,sy%n,(x-int(cx))%n,q])
                rho = math.fsum(f)
                momentum = [math.fsum(f[q]*int(C[q,axis]) for q in range(19)) for axis in range(3)]
                u = [momentum[0]/rho+force_x/2,momentum[1]/rho,momentum[2]/rho]
                speed2 = math.fsum(v*v for v in u)
                for q,(cx,cy,cz) in enumerate(C):
                    cu = int(cx)*u[0]+int(cy)*u[1]+int(cz)*u[2]
                    equilibrium = WEIGHTS[q]*rho*(1+3*cu+4.5*cu*cu-1.5*speed2)
                    source = WEIGHTS[q]*(1-.5*omega)*rho*force_x*(3*(int(cx)-u[0])+9*cu*int(cx))
                    result[z,y,x,q] = f[q]-omega*(f[q]-equilibrium)+source
    return result


def divergence_velocity_ratio(v,wall):
    n = v.shape[0]; dx = H/n
    du_dx = (np.roll(v[...,0],-1,axis=2)-np.roll(v[...,0],1,axis=2))/(2*dx)
    du_dz = (np.roll(v[...,2],-1,axis=0)-np.roll(v[...,2],1,axis=0))/(2*dx)
    yplus = np.roll(v[...,1],-1,axis=1); yminus = np.roll(v[...,1],1,axis=1)
    if wall:
        yplus[:,-1,:] = -v[:,-1,:,1]; yminus[:,0,:] = -v[:,0,:,1]
    div = du_dx+(yplus-yminus)/(2*dx)+du_dz
    rms = np.sqrt(np.mean(np.sum(v*v,axis=-1)))
    return float(H*np.sqrt(np.mean(div*div))/rms) if rms else None


def audit(root,out):
    out.mkdir(parents=True,exist_ok=False); started = time.monotonic()
    own = Path(__file__).resolve().relative_to(Path.cwd().resolve())
    sources = {str(own):sha(own),'crates/hemo-solver-3d/tests/failure_modes.rs':sha('crates/hemo-solver-3d/tests/failure_modes.rs')}
    for p in sources:
        dest = out/'sources'/p; dest.parent.mkdir(parents=True,exist_ok=True); shutil.copyfile(p,dest)
    record = json.loads((root/'results.json').read_text()); contract = json.loads((root/'contract.json').read_text())
    original_hash = sha(root/'results.json')
    assert sha(root/'contract.json') == record['contract_sha256']
    assert contract['source_sha256'] == record['source_sha256']
    # A historical run is bound to its own frozen sources; later development
    # may legitimately change the working tree without changing that run.
    for path,digest in record['source_sha256'].items(): assert sha(root/'sources'/path) == digest
    assert sha(root/'direct_flow_benchmark') == record['binary_sha256'] == contract['binary_sha256']
    binding=contract.get('binary_source_binding')
    if binding is None:
        build = json.loads(Path('data/direct-flow-validation/build-checks/checks.json').read_text())
        assert build['passed'] and build['binary_sha256'] == record['binary_sha256']
        build_sources=Path('data/direct-flow-validation/build-checks/sources')
        assert all(sha(build_sources/p)==h for p,h in build['source_sha256'].items())
    else:
        assert sha(binding['contract_path'])==binding['contract_sha256']
        assert binding['binary_sha256']==record['binary_sha256']
        assert all(sha(Path(binding['source_snapshot_root'])/p)==h for p,h in binding['source_sha256'].items())
    assert not record['clinical_acceptance'] and not record['general_3d_flow_acceptance']
    assert not record['patient_data_loaded'] and not record['upload_or_publication']
    assert len(record['runs']) == len(contract['commands']) == 18
    assert record['passed_all_declared_gates'] and all(record['gates'].values())
    checks = ['all_plan_source_build_binary_and_contract_hashes', 'all_18_reported_gates_pass']
    rows = {}; measurements = {}; max_conversion_error = 0.; max_density_error = 0.
    for row, command in zip(record['runs'],contract['commands'],strict=True):
        case,n,steps,backend = command; name = f'{case}-{n}-{steps}-{backend}'
        assert row['name'] == name and row['status'] == 'completed' and row['exit_code'] == 0 and not row['timed_out']
        assert all(row['resource_gates'].values()) and row['maximum_rss_kib'] > 0
        report = row['report']; path = root/name
        assert json.loads((path/'report.json').read_text()) == report
        assert report['case'] == case and report['dimensions'] == [n,n,n] and report['steps'] == steps
        assert report['cells'] == n**3 and report['status'] == 'numerical_trial_committed'
        assert not report['benchmark_gates_evaluated'] and not report['clinical_acceptance']
        assert report['density_kg_m3'] == RHO and report['dynamic_viscosity_pa_s'] == MU
        assert math.isclose(report['spacing_m'],H/n,rel_tol=1e-15)
        expected_t = .2 if case=='channel' else .05 if case=='shear' else .2/91
        assert math.isclose(report['physical_time_s'],expected_t,rel_tol=1e-15)
        expected_tau = .5+3*NU*report['timestep_s']/(H/n)**2
        assert math.isclose(report['relaxation_time'],expected_tau,rel_tol=2e-15)
        assert report['wall_y'] == (case != 'shear')
        assert report['acceleration_x_m_s2'] == (0. if case=='shear' else 100/RHO)
        assert sha(root/(name+'.stdout')) == row['stdout_sha256'] and sha(root/(name+'.stderr')) == row['stderr_sha256']
        for file,digest in row['output_sha256'].items(): assert sha(path/file) == digest
        assert row['host_rss_measurement'] == 'linux wait4 ru_maxrss KiB'
        assert row['maximum_rss_kib'] <= 2*1024*1024 and row['wall_seconds'] <= 120
        if backend=='vulkan':
            identity = report['backend']
            assert identity['api']=='Vulkan' and identity['device_type']=='DiscreteGpu'
            assert identity['vendor']==0x1002 and identity['device']==0x73ff
            assert row['vram_samples'] > 0 and row['total_vram_bytes']-row['peak_sampled_device_wide_vram_bytes'] >= 1024**3
            assert report['timing']['allocated_gpu_buffer_bytes'] <= 128*1024*1024
        else: assert report['backend']['kind']=='CPU' and report['backend']['threads']==4
        initial = np.fromfile(path/'initial.f32',dtype='<f4').reshape(-1,19).astype(np.float64)
        final = np.fromfile(path/'trial.f32',dtype='<f4').reshape(-1,19).astype(np.float64)
        assert len(initial)==len(final)==n**3 and np.isfinite(final).all()
        rho = final.sum(axis=1); momentum = final@C
        acceleration = float(np.float32(report['acceleration_x_m_s2']*report['timestep_s']**2/report['spacing_m']))
        velocity = momentum/rho[:,None]; velocity[:,0] += .5*acceleration
        velocity *= report['spacing_m']/report['timestep_s']
        stored = np.fromfile(path/'velocity.f64',dtype='<f8').reshape(-1,3)
        stored_rho = np.fromfile(path/'density.f64',dtype='<f8')
        max_conversion_error = max(max_conversion_error,float(np.max(np.abs(velocity-stored))))
        max_density_error = max(max_density_error,float(np.max(np.abs(rho*RHO-stored_rho))))
        np.testing.assert_allclose(velocity,stored,rtol=0,atol=1e-6)
        np.testing.assert_allclose(rho*RHO,stored_rho,rtol=0,atol=.001)
        mass_drift = abs(rho.sum()/initial.sum()-1.)
        assert abs(mass_drift-report['diagnostics']['relative_mass_drift']) < 1e-6 and mass_drift < .002
        mach = float(np.max(np.linalg.norm(velocity,axis=1))*report['timestep_s']/report['spacing_m']*np.sqrt(3))
        assert mach <= report['diagnostics']['maximum_mach']+1e-6 and report['diagnostics']['maximum_mach'] <= .15
        fields = velocity.reshape(n,n,n,3); metric = {'mass_drift':mass_drift,'final_mach':mach,
            'normalized_discrete_divergence':divergence_velocity_ratio(fields,report['wall_y'])}
        if case in ['channel','shear']:
            reference,flow = exact(case,n,expected_t)
            metric['error'] = float(np.linalg.norm(fields-reference)/np.linalg.norm(reference))
            assert abs(metric['error']-record['metrics'][name]['velocity_relative_l2'])<1e-5
            metric['transverse'] = float(np.linalg.norm(fields[...,1:])/np.linalg.norm(fields[...,0]))
            assert metric['transverse'] <= .01
            if case=='channel':
                q = float(fields[...,0].mean()*H**2)
                metric['flow_error'] = abs(q-flow)/abs(flow)
                assert abs(metric['flow_error']-record['metrics'][name]['flow_relative_error'])<1e-5
                inlet = -fields[:,:,0,0].mean()*H**2; outlet = fields[:,:,-1,0].mean()*H**2
                metric['outward_balance_m3_s'] = float(inlet+outlet)
            if n==32: assert metric['error'] <= .05 and (case!='channel' or metric['flow_error'] <= .05)
        rows[name] = row; measurements[name] = metric
    checks += ['all_run_commands_parameters_and_resource_measurements',
               'raw_distribution_to_si_velocity_density_and_mass', 'hardware_vulkan_identity_and_memory_headroom',
               'independent_continuum_reference_at_every_grid']
    for case,t in [('channel',.2),('shear',.05)]:
        for backend in ['cpu','vulkan']:
            names = [f'{case}-{n}-{math.ceil(t*NU/((H/n)**2/30))}-{backend}' for n in [8,16,32]]
            errors = [measurements[name]['error'] for name in names]
            assert errors[0]>errors[1]>errors[2] and errors[0]/errors[1]>=1.25 and errors[1]/errors[2]>=1.25
            if case=='channel':
                flow = [measurements[name]['flow_error'] for name in names]
                assert flow[0]>flow[1]>flow[2]
    checks.append('independent_joint_refinement_and_flow_error_gates')
    base = math.ceil(.2*NU/((H/16)**2/30)); reference,_ = exact('channel',16,.2)
    for backend in ['cpu','vulkan']:
        names = [f'channel-16-{base*k}-{backend}' for k in [1,2,4]]
        v = [np.fromfile(root/name/'velocity.f64',dtype='<f8') for name in names]
        a,b = [float(np.linalg.norm(v[i]-v[i+1])/np.linalg.norm(reference)) for i in [0,1]]
        assert b<=.02 and b<=a
        np.testing.assert_allclose([a,b],list(record['comparisons'][backend+'_time'].values()),rtol=1e-12,atol=1e-15)
    checks.append('fixed_grid_timestep_relaxation_sensitivity')
    for name,row in rows.items():
        if not name.endswith('-cpu'): continue
        peer = name[:-3]+'vulkan'
        assert row['output_sha256']['initial.f32']==rows[peer]['output_sha256']['initial.f32']
        a = np.fromfile(root/name/'velocity.f64',dtype='<f8'); b = np.fromfile(root/peer/'velocity.f64',dtype='<f8')
        assert np.linalg.norm(a-b)/np.linalg.norm(a)<=.005 and np.max(np.abs(a-b))<=1e-4
    checks.append('all_nine_identical_input_cpu_vulkan_pairs')
    one_step_error = {}
    for backend in ['cpu','vulkan']:
        name = 'nonuniform-8-1-'+backend; row = rows[name]
        initial = np.fromfile(root/name/'initial.f32',dtype='<f4')
        actual = np.fromfile(root/name/'trial.f32',dtype='<f4').reshape(8,8,8,19)
        reference = scalar_one_step(initial,row['report']); error = np.abs(actual-reference)
        assert np.all(error <= 2e-7+1e-5*np.abs(reference))
        one_step_error[backend] = float(error.max())
    checks.append('independent_scalar_one_step_all_9728_populations_per_backend')
    assert sha(root/'results.json')==original_hash and all(sha(p)==h for p,h in sources.items())
    result = {'schema':'hemo-direct-flow-independent-audit-v1','passed':True,'checks':checks,
              'benchmark_results_sha256':original_hash,'contract_sha256':sha(root/'contract.json'),
              'source_sha256':sources,'runs':len(rows),'measurements':measurements,
              'maximum_si_velocity_reconstruction_error_m_s':max_conversion_error,
              'maximum_density_reconstruction_error_kg_m3':max_density_error,
              'independent_one_step_maximum_population_error':one_step_error,
              'wall_seconds':time.monotonic()-started,'clinical_acceptance':False,
              'general_3d_flow_acceptance':False,'upload_or_publication':False}
    with (out/'audit.json').open('x') as f: json.dump(result,f,indent=2,allow_nan=False); f.write('\n')
    print(json.dumps({'passed':True,'checks':len(checks),'runs':len(rows),'wall_seconds':result['wall_seconds']}))


if __name__=='__main__':
    parser=argparse.ArgumentParser();parser.add_argument('--root',type=Path,required=True);parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args();audit(args.root,args.output)
