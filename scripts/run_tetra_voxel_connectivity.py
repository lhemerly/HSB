#!/usr/bin/env python3
"""Resource-bounded geometry-only development-grid study."""
import hashlib, json, os, resource, shutil, subprocess, sys, time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
DATA=ROOT/'data/coronary-healthy-validation'
PREP=DATA/'prepared-v5'; OLD=DATA/'tetra-voxel-links-v3'; OUT=DATA/'tetra-voxel-connectivity-v2'

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''):h.update(block)
    return h.hexdigest()
def limits():
    resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3))
    resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
    resource.setrlimit(resource.RLIMIT_CPU,(180,181))

OUT.mkdir()
prep=json.loads((PREP/'preparation.json').read_text()); previous=json.loads((OLD/'run.json').read_text())
assert sha(PREP/'mesh.npz')==prep['output_sha256']['mesh.npz']
assert sha(PREP/'native-source.vtu')==previous['inputs'][str((PREP/'native-source.vtu').relative_to(ROOT))]
assert sha(OLD/'face-labels.u32')==previous['inputs'][str((OLD/'face-labels.u32').relative_to(ROOT))]
exe=ROOT/'target/release/examples/tetra_voxel_connectivity';shutil.copy2(exe,OUT/'tetra_voxel_connectivity')
inputs={str(p.relative_to(ROOT)):sha(p) for p in (PREP/'mesh.npz',PREP/'native-source.vtu',PREP/'preparation.json',OLD/'face-labels.u32',OUT/'tetra_voxel_connectivity')}
sources=['crates/hemo-geom/src/spatial.rs','crates/hemo-geom/src/voxel_links.rs','crates/hemo-geom/src/voxel_map.rs','crates/hemo-fields/examples/tetra_voxel_connectivity.rs','scripts/run_tetra_voxel_connectivity.py','docs/tetra-voxel-connectivity-refinement-plan.md']
for src in sources:
    dst=OUT/'sources'/src;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(ROOT/src,dst)
results={'inputs':inputs,'source_sha256':{s:sha(ROOT/s) for s in sources},'limits':{'seconds':180,'address_space_bytes':6*1024**3,'file_bytes':100*1024**2,'candidate_tests':50_000_000,'trace_work_each':150_000_000,'links_each':2_000_000},'grids':{}}
for n in (48,72,96,144):
    directory=OUT/f'grid-{n}';start=time.monotonic()
    with (OUT/f'grid-{n}.stdout').open('wb') as stdout,(OUT/f'grid-{n}.stderr').open('wb') as stderr:
        p=subprocess.Popen([str(OUT/'tetra_voxel_connectivity'),str(PREP/'native-source.vtu'),str(OLD/'face-labels.u32'),str(n),str(directory)],stdout=stdout,stderr=stderr,preexec_fn=limits)
        timeout=False
        while True:
            pid, status, usage=os.wait4(p.pid,os.WNOHANG)
            if pid: break
            if time.monotonic()-start>=180:
                timeout=True; p.kill(); pid,status,usage=os.wait4(p.pid,0); break
            time.sleep(0.1)
        p.returncode=os.waitstatus_to_exitcode(status)
        row={'exit_code':p.returncode,'timeout':timeout,'peak_rss_kib':usage.ru_maxrss}
    row['wall_seconds']=time.monotonic()-start
    row['output_sha256']={p.name:sha(p) for p in directory.iterdir() if p.is_file()} if directory.exists() else {}
    if row['exit_code']==0:
        row['report']=json.loads((directory/'report.json').read_text())
        if n==48:
            row['previous_mask_identical']=sha(directory/'mask.u8')==sha(OLD/'data/mask.u8')
            old_report=json.loads((OLD/'data/report.json').read_text());counts=row['report']['boundary_counts']
            translated={('wall' if k=='1' else f'port_{k}' if int(k)<=27 else {'28':'no_hit','29':'parallel','30':'endpoint','31':'conflicting_labels','32':'multiple_crossings','33':'unspecified','34':'outer_grid'}[k]):v for k,v in counts.items()}
            row['previous_boundary_counts_identical']=translated==old_report['counts']
    results['grids'][str(n)]=row
    (OUT/'run.json').write_text(json.dumps(results,indent=2)+'\n')
    print(json.dumps({'grid':n,'exit_code':row['exit_code'],'timeout':row['timeout'],'wall_seconds':row['wall_seconds'],'peak_rss_kib':row.get('peak_rss_kib')}),flush=True)
if any(row['exit_code']!=0 for row in results['grids'].values()) or not all(results['grids']['48'].get(k) for k in ('previous_mask_identical','previous_boundary_counts_identical')):sys.exit(1)
