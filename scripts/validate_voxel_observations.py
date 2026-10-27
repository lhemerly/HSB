#!/usr/bin/env python3
"""Independently audit every periodic plane and pressure gauge in saved synthetic states."""
import argparse, hashlib, json, math, os, shutil, signal, subprocess, time
from pathlib import Path
import numpy as np
import benchmark_direct_flow as common
from benchmark_voxel_adapter import C, OP, W

CASES = {
    'irregular': Path('data/direct-flow-validation/voxel-adapter-v2/irregular-8-91-cpu'),
    'taylor': Path('data/direct-flow-validation/voxel-taylor-v1/equilibrium/taylor-16-91-cpu'),
    'tube': Path('data/direct-flow-validation/voxel-adapter-v2/tube-24-245-cpu'),
}
def sha(p):
    with open(p, 'rb') as f: return hashlib.file_digest(f, 'sha256').hexdigest()

def audit(folder):
    r=json.loads((folder/'report.json').read_text()); n=r['n']; h=r['spacing_m']; dt=r['timestep_s']; rho0=r['density_kg_m3']
    mask=np.fromfile(folder/'mask.u8',dtype='u1').reshape(n,n,n).astype(bool)
    mass_scale=rho0*h**3; times={}; arrays={}; checks=[]
    for stage in ('before','after'):
        f=np.fromfile(folder/(stage+'.f32'),dtype='<f4').reshape(n,n,n,19).astype('f8')+W
        arrays[stage]=f; density=f.sum(axis=-1)*rho0
        references={'mean':math.fsum(density[mask].flat)/int(mask.sum()),'fixed':1059.}
        pressures={}
        for gauge in r[stage]['gauges']:
            name=gauge['name']; expected=(density-references[name])*(h/dt)**2/3
            actual=np.fromfile(folder/(stage+'-'+name+'.f64'),dtype='<f8').reshape(n,n,n)
            error=float(np.max(np.abs(actual[mask]-expected[mask])))
            tolerance=1e-9+1e-10*float(np.max(np.abs(expected[mask])))
            checks.append(error<=tolerance and np.all(actual[~mask]==0) and abs(gauge['reference_density_kg_m3']-references[name])<=1e-10)
            pressures[name]={'max_error_pa':error,'tolerance_pa':tolerance}
        # Gather each directed link once, independently from the API's per-plane walk.
        pos=[[[] for _ in range(n)] for _ in range(3)]; neg=[[[] for _ in range(n)] for _ in range(3)]
        counts=np.zeros((3,n,4),dtype=int)
        for z,y,x in np.argwhere(mask):
            coord=(int(x),int(y),int(z))
            for q, d in enumerate(C):
                dst=tuple((coord[k]+int(d[k]))%n for k in range(3)); fluid=mask[dst[2],dst[1],dst[0]]
                value=float(f[z,y,x,q])
                for axis in range(3):
                    sign=int(d[axis])
                    if not sign: continue
                    plane=coord[axis] if sign>0 else (coord[axis]-1)%n
                    counts[axis,plane,(0 if sign>0 else 1) if fluid else (2 if sign>0 else 3)] += 1
                    if fluid: (pos if sign>0 else neg)[axis][plane].append(value)
        expected=np.array([[(math.fsum(pos[a][i])-math.fsum(neg[a][i]))*mass_scale for i in range(n)] for a in range(3)])
        max_error=0.; max_tolerance=0.
        for plane in r[stage]['planes']:
            a='xyz'.index(plane['axis']); layer=plane['layer']; sign=1 if plane['normal']=='positive' else -1
            reference=sign*expected[a,layer]; err=abs(plane['mass_kg']-reference); tol=1e-20+1e-10*abs(reference)
            max_error=max(max_error,err);max_tolerance=max(max_tolerance,tol)
            counts_seen=[plane['forward_open'],plane['reverse_open'],plane['forward_blocked'],plane['reverse_blocked']]
            checks.append(err<=tol and counts_seen==counts[a,layer].tolist() and abs(plane['mass_rate_kg_s']-reference/dt)<=tol/dt and abs(plane['nominal_volume_rate_m3_s']-reference/dt/rho0)<=tol/dt/rho0)
        checks.append(len(r[stage]['planes'])==6*n)
        times[stage]={'pressure':pressures,'max_transfer_error_kg':max_error,'largest_transfer_tolerance_kg':max_tolerance,'blocked_links':int(counts[:,:,2:].sum()),'wrap_open_links':int(counts[:,-1,:2].sum())}
        if stage=='before': transfer=expected
    old=arrays['before']; after=arrays['after']; streamed=np.empty_like(old)
    for q,(cx,cy,cz) in enumerate(C):
        shift=(int(cz),int(cy),int(cx)); source=np.roll(old[...,q],shift,axis=(0,1,2)); source_fluid=np.roll(mask,shift,axis=(0,1,2))
        streamed[...,q]=np.where(mask,np.where(source_fluid,source,old[...,OP[q]]),old[...,q])
    slabs=[]
    for axis in range(3):
        lo,hi=2,5; grid=np.indices((n,n,n))[2-axis]; slab=mask & (grid>=lo) & (grid<=hi)
        mass0=math.fsum(old[slab].flat)*mass_scale; mass1=math.fsum(after[slab].flat)*mass_scale
        collision=(math.fsum(after[slab].flat)-math.fsum(streamed[slab].flat))*mass_scale
        residual=(mass1-mass0)-(transfer[axis,lo-1]-transfer[axis,hi]+collision)
        tol=1e-12+1e-10*mass0; checks.append(abs(residual)<=tol)
        slabs.append({'axis':'xyz'[axis],'initial_mass_kg':mass0,'collision_mass_change_kg':collision,'residual_kg':residual,'tolerance_kg':tol})
    return {'passed':all(checks),'checks':len(checks),'stages':times,'slabs':slabs}

def main(out):
    out.mkdir(parents=True,exist_ok=False); started=time.monotonic()
    script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[Path('docs/voxel-observation-plan.md'),Path('HEART_VISION.md'),Path('HEART_SPEC_ADJUSTMENT.md'),Path('Cargo.toml'),Path('Cargo.lock'),script,Path('scripts/benchmark_direct_flow.py'),Path('scripts/benchmark_voxel_adapter.py')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        dest=out/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    cmd=['cargo','+1.99.0','build','--release','--locked','--offline','-p','hemo-solver-3d','--features','gpu','--example','voxel_observation_probe']
    build=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=300)
    (out/'build.stdout').write_bytes(build.stdout);(out/'build.stderr').write_bytes(build.stderr)
    if build.returncode: raise RuntimeError('build failed')
    exe=out/'probe';shutil.copy2('target/release/examples/voxel_observation_probe',exe)
    card=common.card_counters();rows=[]
    for case,source in CASES.items():
        for backend in ('cpu','vulkan'):
            name=case+'-'+backend; target=out/name; cmd=[str(exe),case,str(source),backend,str(target)]
            before=common.used_bytes(card) if backend=='vulkan' and card else None
            total=int((card/'mem_info_vram_total').read_text()) if backend=='vulkan' and card else None
            if backend=='vulkan' and (before is None or total-before<common.GPU_HEADROOM): raise RuntimeError('insufficient GPU headroom')
            peak=before;samples=0;begin=time.monotonic();timed_out=False
            with (out/(name+'.stdout')).open('x') as stdout,(out/(name+'.stderr')).open('x') as stderr:
                p=subprocess.Popen(cmd,stdout=stdout,stderr=stderr,start_new_session=True)
                while True:
                    pid,status,usage=os.wait4(p.pid,os.WNOHANG)
                    if pid: code=os.waitstatus_to_exitcode(status);p.returncode=code;break
                    if backend=='vulkan':
                        v=common.used_bytes(card)
                        if v is not None: peak=max(peak,v);samples+=1
                    if time.monotonic()-begin>120 or time.monotonic()-started>1800:
                        timed_out=True
                        try: os.killpg(p.pid,signal.SIGKILL)
                        except ProcessLookupError: pass
                    time.sleep(.01)
            wall=time.monotonic()-begin
            report=json.loads((target/'report.json').read_text()) if (target/'report.json').exists() else None
            gpu_ok=backend!='vulkan' or (samples>0 and total-peak>=common.GPU_HEADROOM and report and report['device']['backend']=='Vulkan' and report['device']['device_type']!='Cpu' and report['device']['allocated_gpu_buffer_bytes']<=common.GPU_BUFFER_BUDGET)
            resources=not timed_out and wall<=120 and usage.ru_maxrss<=common.CPU_RSS_BUDGET_KIB and bool(gpu_ok)
            result=audit(target) if report and code==0 else {'passed':False}
            row={'name':name,'command':cmd,'input_sha256':{p:sha(source/p) for p in ('mask.u8','shifted.f32')},'output_sha256':{p.name:sha(p) for p in target.iterdir()} if target.exists() else {},'exit_code':code,'timed_out':timed_out,'wall_s':wall,'maximum_rss_kib':usage.ru_maxrss,'vram_initial':before,'vram_peak_device_wide':peak,'vram_total':total,'vram_samples':samples,'resource_passed':resources,'device':report['device'] if report else None,'audit':result}
            rows.append(row);print(json.dumps({'name':name,'passed':result['passed'],'resource_passed':resources,'wall_s':wall}),flush=True)
            if not result['passed'] or not resources: break
        if not rows[-1]['audit']['passed'] or not rows[-1]['resource_passed']: break
    source_unchanged=all(sha(p)==v for p,v in hashes.items())
    same_input=all(rows[i]['input_sha256']==rows[i+1]['input_sha256'] for i in range(0,len(rows)-1,2))
    output_bytes=common.disk_bytes(out);passed=len(rows)==6 and all(x['audit']['passed'] and x['resource_passed'] for x in rows) and source_unchanged and same_input and output_bytes<=1024**3 and time.monotonic()-started<=1800
    result={'schema':'voxel-observation-audit-v1','passed':passed,'source_sha256':hashes,'binary_sha256':sha(exe),'build_command':['cargo','+1.99.0','build','--release','--locked','--offline','-p','hemo-solver-3d','--features','gpu','--example','voxel_observation_probe'],'build_stdout_sha256':sha(out/'build.stdout'),'build_stderr_sha256':sha(out/'build.stderr'),'source_unchanged':source_unchanged,'same_input_per_backend':same_input,'runs':rows,'output_bytes':output_bytes,'wall_s':time.monotonic()-started,'clinical_acceptance':False,'coupling_accepted':False}
    (out/'results.json').write_text(json.dumps(result,indent=2)+'\n');return passed

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);args=p.parse_args();raise SystemExit(0 if main(args.output) else 2)
