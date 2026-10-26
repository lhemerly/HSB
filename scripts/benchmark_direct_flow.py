#!/usr/bin/env python3
"""Run the predeclared local CPU/Vulkan D3Q19 analytical benchmark.

No patient data, remote compute, training, upload or publication. Every run,
including rejected trials, is retained with exact command and resource records.
"""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import platform
import shutil
import signal
import subprocess
import time

import numpy as np

PLAN = Path('docs/direct-flow-benchmark-plan.md')
PLAN_SHA256 = '3f8a560ffc7f8e1c91b3b79b81f493bdec5ba219d5e72b4150dd29755408e844'
ADDENDUM = Path('docs/direct-flow-benchmark-measurement-addendum.md')
ADDENDUM_SHA256 = '31ed9416b4656ba5e08241ebd78eb04b48f7cf0aacec29302f1cb405d70dd705'
H, RHO, MU = .004, 1060., .004
NU = MU/RHO
CPU_RSS_BUDGET_KIB = 2*1024*1024
GPU_BUFFER_BUDGET = 128*1024*1024
GPU_HEADROOM = 1024**3
RUN_LIMIT_S, CAMPAIGN_LIMIT_S, DISK_LIMIT = 120, 1800, 1024**3


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def save(path, value):
    with path.open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False); stream.write('\n')


def binary_source_binding(path, binary):
    if path is None:
        return None
    record = json.loads(path.read_text())
    assert sha(binary) == record['binary_sha256'], 'frozen binary digest mismatch'
    snapshots = path.parent/'sources'
    for source, digest in record['source_sha256'].items():
        assert sha(snapshots/source) == digest, ('frozen source snapshot mismatch', source)
    return {'contract_path':str(path),'contract_sha256':sha(path),'binary_sha256':record['binary_sha256'],
            'source_snapshot_root':str(snapshots),'source_sha256':record['source_sha256']}


def analytical(case, n, t):
    y = (np.arange(n)+.5)*H/n
    velocity = np.zeros((n, n, n, 3), dtype=np.float64)
    if case == 'channel':
        odd = np.arange(1, 10001, 2, dtype=np.float64)[:, None]
        rates = NU*(odd*np.pi/H)**2
        coefficient = 4*(100/RHO)*H**2/(NU*np.pi**3)
        profile = coefficient*np.sum((1-np.exp(-rates*t))*np.sin(odd*np.pi*y[None]/H)/odd**3, axis=0)
        velocity[:, :, :, 0] = profile[None, :, None]
        mean = 8*(100/RHO)*H**2/(NU*np.pi**4)*np.sum((1-np.exp(-rates[:, 0]*t))/odd[:, 0]**4)
        return velocity, float(mean*H**2)
    if case == 'shear':
        phase = np.sin(2*np.pi*y/H)
        velocity[:, :, :, 0] = .01*np.exp(-2*NU*(2*np.pi/H)**2*t)*phase[:, None, None]*phase[None, :, None]
        return velocity, None
    raise ValueError('no analytical continuum reference for this case')


def independent_one_step(initial, n, report):
    # Independent f64 stream/collision calculation, initialized from the exact
    # recorded f32 distributions; no Rust or GPU output is used as an input.
    c = np.array([[0,0,0],[1,0,0],[-1,0,0],[0,1,0],[0,-1,0],[0,0,1],[0,0,-1],
        [1,1,0],[-1,-1,0],[1,-1,0],[-1,1,0],[1,0,1],[-1,0,-1],[1,0,-1],[-1,0,1],
        [0,1,1],[0,-1,-1],[0,1,-1],[0,-1,1]], dtype=int)
    opposite = [0,2,1,4,3,6,5,8,7,10,9,12,11,14,13,16,15,18,17]
    w = np.array([1/3]+[1/18]*6+[1/36]*12, dtype=np.float32).astype(np.float64)
    np.testing.assert_allclose(np.einsum('q,qi,qj->ij',w,c,c),np.eye(3)/3,rtol=0,atol=1e-8)
    old = np.asarray(initial, dtype=np.float64).reshape(n,n,n,19)
    streamed = np.empty_like(old)
    for q, (cx,cy,cz) in enumerate(c):
        streamed[...,q] = np.roll(old[...,q], (cz,cy,cx), axis=(0,1,2))
        if report['wall_y'] and cy == 1: streamed[:,0,:,q] = old[:,0,:,opposite[q]]
        if report['wall_y'] and cy == -1: streamed[:,-1,:,q] = old[:,-1,:,opposite[q]]
    rho = np.sum(streamed,axis=-1)
    momentum = np.einsum('...q,qa->...a',streamed,c)
    acceleration = float(np.float32(report['acceleration_x_m_s2']*report['timestep_s']**2/report['spacing_m']))
    omega = float(np.float32(1/report['relaxation_time']))
    velocity = momentum/rho[...,None]; velocity[...,0] += .5*acceleration
    cu = np.einsum('...a,qa->...q',velocity,c)
    speed2 = np.sum(velocity*velocity,axis=-1)
    equilibrium = w*rho[...,None]*(1+3*cu+4.5*cu**2-1.5*speed2[...,None])
    force = w*(1-.5*omega)*rho[...,None]*acceleration*(3*(c[:,0]-velocity[...,0,None])+9*cu*c[:,0])
    return streamed-omega*(streamed-equilibrium)+force


def card_counters():
    cards = []
    for p in Path('/sys/class/drm').glob('card[0-9]*/device'):
        try:
            if (p/'vendor').read_text().strip() == '0x1002' and (p/'device').read_text().strip() == '0x73ff':
                cards.append(p)
        except OSError:
            pass
    if len(cards) != 1:
        return None
    return cards[0]


def used_bytes(card):
    try: return int((card/'mem_info_vram_used').read_text())
    except (OSError, ValueError): return None


def disk_bytes(path):
    return sum(p.stat().st_size for p in path.rglob('*') if p.is_file())


def relative(numerator, denominator):
    return float(numerator/denominator) if np.isfinite(denominator) and denominator > 0 else None


def run_one(out, binary, case, n, steps, backend, card, campaign_start):
    name = f'{case}-{n}-{steps}-{backend}'; target = out/name
    stdout, stderr = [out/(name+suffix) for suffix in ['.stdout', '.stderr']]
    command = [str(binary),case,str(n),str(steps),backend,str(target)]
    total_vram = int((card/'mem_info_vram_total').read_text()) if backend == 'vulkan' and card else None
    before = used_bytes(card) if backend == 'vulkan' and card else None
    if backend == 'vulkan' and (total_vram is None or before is None or total_vram-before < GPU_HEADROOM):
        return {'name':name,'command':command,'status':'not_started_insufficient_or_unknown_vram_headroom',
                'total_vram_bytes':total_vram,'initial_vram_bytes':before}
    begin = time.monotonic(); peak = before; samples = 0; timed_out = False; termination_at = None
    env = dict(os.environ, LC_ALL='C')
    with stdout.open('x') as o, stderr.open('x') as e:
        process = subprocess.Popen(command,stdout=o,stderr=e,env=env,start_new_session=True)
        while True:
            pid, status, usage = os.wait4(process.pid, os.WNOHANG)
            if pid:
                exit_code = os.waitstatus_to_exitcode(status)
                process.returncode = exit_code
                break
            if backend == 'vulkan' and card:
                current = used_bytes(card)
                if current is not None: peak = max(peak,current); samples += 1
            now = time.monotonic()
            if termination_at is None and (now-begin > RUN_LIMIT_S or now-campaign_start > CAMPAIGN_LIMIT_S):
                timed_out = True; termination_at = now
                try: os.killpg(process.pid,signal.SIGTERM)
                except ProcessLookupError: pass
            elif termination_at is not None and now-termination_at > 2:
                try: os.killpg(process.pid,signal.SIGKILL)
                except ProcessLookupError: pass
            time.sleep(.01)
    result = {'name':name,'command':command,'exit_code':exit_code,'timed_out':timed_out,
              'wall_seconds':time.monotonic()-begin,'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr),
              'initial_vram_bytes':before, 'host_rss_measurement':'linux wait4 ru_maxrss KiB',
              'maximum_rss_kib':usage.ru_maxrss,'user_cpu_seconds':usage.ru_utime,'system_cpu_seconds':usage.ru_stime,
              'peak_sampled_device_wide_vram_bytes':peak,'total_vram_bytes':total_vram,'vram_samples':samples}
    report = target/'report.json'; failure = target/'failure.json'
    if report.exists(): result['report'] = json.loads(report.read_text())
    if failure.exists(): result['failure'] = json.loads(failure.read_text())
    result['output_sha256'] = {p.name:sha(p) for p in sorted(target.iterdir()) if p.is_file()} if target.exists() else {}
    result['status'] = 'completed' if exit_code == 0 and not timed_out and report.exists() else 'failed_or_timed_out'
    result['resource_gates'] = {'elapsed_below_120s':not timed_out and result['wall_seconds'] <= RUN_LIMIT_S,
        'host_rss_below_2gib':result['maximum_rss_kib'] is not None and result['maximum_rss_kib'] <= CPU_RSS_BUDGET_KIB,
        'gpu_buffer_below_128mib':backend != 'vulkan' or ('report' in result and result['report']['timing']['allocated_gpu_buffer_bytes'] <= GPU_BUFFER_BUDGET),
        'gpu_headroom_at_least_1gib':backend != 'vulkan' or (total_vram is not None and peak is not None and samples > 0 and total_vram-peak >= GPU_HEADROOM)}
    save(out/(name+'.run.json'),result)
    print(json.dumps({'event':'run','name':name,'status':result['status'],'seconds':result['wall_seconds']}),flush=True)
    return result


def analyse(out, runs):
    byname = {r['name']:r for r in runs}; results = {}; comparisons = {}; gates = {}
    all_completed = len(runs) == 18 and all(r['status'] == 'completed' for r in runs)
    gates['all_runs_completed'] = all_completed
    gates['all_resource_limits'] = all(all(r.get('resource_gates',{}).values()) and bool(r.get('resource_gates')) for r in runs)
    for row in runs:
        if row['status'] != 'completed': continue
        r = row['report']; n = r['dimensions'][0]; runpath = out/row['name']
        v = np.fromfile(runpath/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        density = np.fromfile(runpath/'density.f64',dtype='<f8'); d = r['diagnostics']
        metric = {'finite_fields':bool(np.isfinite(v).all() and np.isfinite(density).all()),
            'positive_density':bool(np.all(density>0)), 'maximum_mach':d['maximum_mach'],
            'relative_mass_drift':d['relative_mass_drift'],
            'final_maximum_density_departure':float(np.max(np.abs(density/RHO-1)))}
        metric['basic_gate'] = metric['finite_fields'] and metric['positive_density'] and d['maximum_mach'] <= .15 and d['relative_mass_drift'] <= .002
        if r['case'] in ['channel','shear']:
            reference, exact_q = analytical(r['case'],n,r['physical_time_s'])
            metric['velocity_relative_l2'] = float(np.linalg.norm(v-reference)/np.linalg.norm(reference))
            metric['transverse_relative_l2'] = relative(np.linalg.norm(v[...,1:]),np.linalg.norm(v[...,0]))
            metric['transverse_gate'] = metric['transverse_relative_l2'] is not None and metric['transverse_relative_l2'] <= .01
            if r['case'] == 'channel':
                q = float(np.mean(v[...,0])*H**2)
                inlet = -float(np.mean(v[:,:,0,0])*H**2); outlet = float(np.mean(v[:,:,-1,0])*H**2)
                metric.update(flow_m3_s=q, reference_flow_m3_s=exact_q,
                    flow_relative_error=abs(q-exact_q)/abs(exact_q), outward_inlet_m3_s=inlet,
                    outward_outlet_m3_s=outlet, outward_net_m3_s=inlet+outlet,
                    imposed_pressure_drop_pa=100*H)
        results[row['name']] = metric
    gates['finite_mass_mach_all'] = all(r['status']=='completed' and results[r['name']]['basic_gate'] for r in runs)
    gates['transverse_all_analytic'] = all(results[r['name']]['transverse_gate'] for r in runs
        if r['status']=='completed' and r['report']['case'] in ['channel','shear']) and all_completed
    for case in ['channel','shear']:
        for backend in ['cpu','vulkan']:
            ids = [next(r['name'] for r in runs if r['status']=='completed' and r['report']['case']==case
                        and r['report']['backend']['kind']==('CPU' if backend=='cpu' else 'hardware GPU')
                        and r['report']['dimensions'][0]==n and r['report']['steps']==math.ceil((.2 if case=='channel' else .05)*NU/((H/n)**2/30)))
                   for n in [8,16,32]] if all_completed else []
            if not ids:
                gates[f'{case}_{backend}_refinement'] = False; gates[f'{case}_{backend}_fine_accuracy'] = False
                continue
            errors = [results[x]['velocity_relative_l2'] for x in ids]
            ratios = [relative(errors[0],errors[1]),relative(errors[1],errors[2])]
            good = (errors[0]>errors[1]>errors[2] and all(r is not None and r>=1.25 for r in ratios))
            if case == 'channel':
                qerrors = [results[x]['flow_relative_error'] for x in ids]
                good = good and qerrors[0]>qerrors[1]>qerrors[2]
                gates[f'{case}_{backend}_fine_flow'] = qerrors[-1] <= .05
            gates[f'{case}_{backend}_refinement'] = good
            gates[f'{case}_{backend}_fine_accuracy'] = errors[-1] <= .05
            comparisons[f'{case}_{backend}_spatial'] = {'errors':errors,'ratios':ratios,
                'flow_errors':qerrors if case=='channel' else None}
    nominal = math.ceil(.2*NU/((H/16)**2/30))
    for backend in ['cpu','vulkan']:
        names = [f'channel-16-{nominal*k}-{backend}' for k in [1,2,4]]
        if not all(name in results for name in names):
            gates[f'{backend}_fixed_grid_time_sensitivity'] = False; continue
        values = [np.fromfile(out/name/'velocity.f64',dtype='<f8') for name in names]
        reference,_ = analytical('channel',16,.2); denom = np.linalg.norm(reference)
        d1 = float(np.linalg.norm(values[0]-values[1])/denom); d2 = float(np.linalg.norm(values[1]-values[2])/denom)
        comparisons[f'{backend}_time'] = {'coarse_to_middle':d1,'middle_to_fine':d2}
        gates[f'{backend}_fixed_grid_time_sensitivity'] = d2 <= .02 and d2 <= d1
    for row in runs:
        if row['name'].endswith('-cpu'):
            other = row['name'][:-3]+'vulkan'
            if row['name'] not in results or other not in results:
                gates['parity_'+row['name']] = False; continue
            peer = byname[other]
            same_input = row['output_sha256']['initial.f32'] == peer['output_sha256']['initial.f32']
            x = np.fromfile(out/row['name']/'velocity.f64',dtype='<f8')
            y = np.fromfile(out/other/'velocity.f64',dtype='<f8')
            delta = x-y; difference = relative(np.linalg.norm(delta),np.linalg.norm(x))
            maximum = float(np.max(np.abs(delta)))
            comparisons['parity_'+row['name']] = {'same_initial_state':same_input,'velocity_relative_l2':difference,'max_absolute_m_s':maximum}
            gates['parity_'+row['name']] = same_input and difference is not None and difference <= .005 and maximum <= 1e-4
    for backend in ['cpu','vulkan']:
        name = 'nonuniform-8-1-'+backend
        if name not in results:
            gates['independent_one_step_'+backend] = False; continue
        r = byname[name]['report']; initial = np.fromfile(out/name/'initial.f32',dtype='<f4')
        actual = np.fromfile(out/name/'trial.f32',dtype='<f4').reshape(8,8,8,19)
        expected = independent_one_step(initial,8,r)
        tolerance = 2e-7+1e-5*np.abs(expected)
        error = np.abs(actual-expected)
        comparisons['independent_one_step_'+backend] = {'maximum_population_error':float(error.max()),
            'maximum_tolerance_fraction':float(np.max(error/tolerance)),'populations':int(error.size)}
        gates['independent_one_step_'+backend] = bool(np.all(error <= tolerance))
    return results, comparisons, gates


def main(out, binary, source_contract):
    assert sha(PLAN)==PLAN_SHA256, 'predeclared benchmark plan changed'
    assert sha(ADDENDUM)==ADDENDUM_SHA256, 'predeclared measurement addendum changed'
    out.mkdir(parents=True, exist_ok=False); start = time.monotonic()
    binding = binary_source_binding(source_contract,binary)
    paths = [Path(__file__).resolve().relative_to(Path.cwd().resolve()),PLAN,ADDENDUM,Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    sources = {str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        dest = out/'sources'/p; dest.parent.mkdir(parents=True,exist_ok=True); shutil.copyfile(p,dest)
    executable = out/'direct_flow_benchmark'; shutil.copy2(binary,executable)
    binary_sha = sha(executable)
    card = card_counters()
    cases = [('nonuniform',8,1)]
    for case, t in [('channel',.2),('shear',.05)]:
        for n in [8,16,32]: cases.append((case,n,math.ceil(t*NU/((H/n)**2/30))))
    nominal = math.ceil(.2*NU/((H/16)**2/30))
    cases += [('channel',16,nominal*2),('channel',16,nominal*4)]
    commands = [[case,n,steps,backend] for case,n,steps in cases for backend in ['cpu','vulkan']]
    machine = {'os':platform.platform(),'python':platform.python_version(),'numpy':np.__version__,
               'cpu':next((x.split(':',1)[1].strip() for x in Path('/proc/cpuinfo').read_text().splitlines() if x.startswith('model name')),None),
               'rustc':subprocess.check_output(['rustc','+1.99.0','--version'],text=True).strip(),
               'gpu_sysfs_device':str(card) if card else None,'precision':'f32','cpu_threads':4}
    for name,cmd in [('vulkan-summary',['vulkaninfo','--summary']),('pci',['lspci','-nn'])]:
        with (out/(name+'.stdout')).open('x') as o, (out/(name+'.stderr')).open('x') as e:
            p = subprocess.run(cmd,stdout=o,stderr=e)
        machine[name+'_exit_code'] = p.returncode
    save(out/'contract.json',{'schema':'hemo-direct-flow-benchmark-contract-v1','plan_sha256':PLAN_SHA256,
        'source_sha256':sources,'binary_sha256':binary_sha,'binary_source_binding':binding,'machine':machine,'commands':commands,
        'measurement_addendum_sha256':sha(ADDENDUM),'max_run_seconds':RUN_LIMIT_S,
        'max_campaign_seconds':CAMPAIGN_LIMIT_S,'max_output_bytes':DISK_LIMIT,
        'started_unix_ns':time.time_ns(),'physical_units':'SI at benchmark interface, f32 lattice internally',
        'clinical_acceptance':False,'patient_data_loaded':False,'upload_or_publication':False})
    runs = []
    for case,n,steps,backend in commands:
        if time.monotonic()-start > CAMPAIGN_LIMIT_S or disk_bytes(out) > DISK_LIMIT:
            print('Campaign resource limit reached; remaining runs not started',flush=True); break
        runs.append(run_one(out,executable,case,n,steps,backend,card,start))
    results, comparisons, gates = analyse(out,runs)
    gates['all_declared_runs_present'] = len(runs)==len(commands)
    gates['campaign_time_and_disk'] = time.monotonic()-start<=CAMPAIGN_LIMIT_S and disk_bytes(out)<=DISK_LIMIT
    assert all(sha(p)==h for p,h in sources.items()) and sha(executable)==binary_sha
    result = {'schema':'hemo-direct-flow-benchmark-results-v1','plan_sha256':PLAN_SHA256,
        'contract_sha256':sha(out/'contract.json'),'runs':runs,'metrics':results,'comparisons':comparisons,
        'gates':gates,'passed_all_declared_gates':all(gates.values()),
        'failed_gates':[k for k,v in gates.items() if not v],
        'source_sha256':sources,'binary_sha256':binary_sha,'wall_seconds':time.monotonic()-start,
        'output_bytes_before_results':disk_bytes(out),'clinical_acceptance':False,
        'general_3d_flow_acceptance':False,'patient_data_loaded':False,'upload_or_publication':False}
    save(out/'results.json',result)
    print(json.dumps({'event':'complete','passed':result['passed_all_declared_gates'],
                      'failed_gates':result['failed_gates'],'wall_seconds':result['wall_seconds']}),flush=True)
    return result['passed_all_declared_gates']


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    parser.add_argument('--binary',type=Path,required=True)
    parser.add_argument('--binary-source-contract',type=Path)
    args = parser.parse_args()
    raise SystemExit(0 if main(args.output,args.binary,args.binary_source_contract) else 2)
