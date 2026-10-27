#!/usr/bin/env python3
"""Retain focused stationary link-barrier verification and hardware output."""
import hashlib, json, shutil, subprocess, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
OUT=ROOT/'data/direct-flow-validation/voxel-barriers-v1'

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(4*1024*1024),b''):h.update(chunk)
    return h.hexdigest()
OUT.mkdir()
sources=['Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/gpu.rs','crates/hemo-solver-3d/src/voxel/observe.rs','crates/hemo-solver-3d/src/voxel/step.wgsl','crates/hemo-solver-3d/tests/voxel_barriers.rs','crates/hemo-solver-3d/tests/voxel.rs','crates/hemo-coupling/Cargo.toml','crates/hemo-coupling/src/voxel_barriers.rs','crates/hemo-coupling/tests/voxel_barriers.rs','crates/hemo-geom/src/voxel_links.rs','crates/hemo-geom/src/voxel_map.rs','crates/hemo-geom/src/spatial.rs','docs/voxel-internal-link-barriers-plan.md','scripts/validate_voxel_barriers.py']
for s in sources:
    dst=OUT/'sources'/s;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/s,dst)
cmds={
 'solver-cpu':['cargo','+1.88.0','test','-p','hemo-solver-3d','--test','voxel_barriers','--test','voxel','--locked','--offline'],
 'geometry-cpu':['cargo','+1.88.0','test','-p','hemo-coupling','--features','voxel-geometry','--test','voxel_barriers','--locked','--offline','--','--nocapture'],
 'geometry-vulkan':['cargo','+1.88.0','test','-p','hemo-coupling','--features','voxel-geometry,pressure-channel-gpu','--test','voxel_barriers','gpu_barrier_matches_cpu_on_synthetic_two_box_case','--locked','--offline','--','--ignored','--nocapture'],
 'mask-vulkan':['cargo','+1.88.0','test','-p','hemo-solver-3d','--features','gpu','--test','voxel','gpu_parity_cancellation_and_failure_report_progress','--locked','--offline','--','--ignored','--nocapture'],
}
rows={}
for name,cmd in cmds.items():
    start=time.monotonic()
    with (OUT/f'{name}.stdout').open('wb') as out,(OUT/f'{name}.stderr').open('wb') as err:
        try:
            p=subprocess.run(cmd,cwd=ROOT,stdout=out,stderr=err,timeout=180)
            status={'exit_code':p.returncode,'timeout':False}
        except subprocess.TimeoutExpired:status={'exit_code':None,'timeout':True}
    status.update({'command':cmd,'wall_seconds':time.monotonic()-start,'stdout_sha256':sha(OUT/f'{name}.stdout'),'stderr_sha256':sha(OUT/f'{name}.stderr')})
    rows[name]=status;(OUT/'checks.json').write_text(json.dumps({'sources':{s:sha(OUT/'sources'/s) for s in sources},'checks':rows},indent=2)+'\n')
    print(name,status['exit_code'],round(status['wall_seconds'],2),flush=True)
    if status['exit_code']!=0:raise SystemExit(1)
