#!/usr/bin/env python3
"""Trace already-admitted public development geometry; not a physical solver."""
import hashlib, json, resource, shutil, subprocess, sys, time
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1]
PREP=ROOT/'data/coronary-healthy-validation/prepared-v5'
OUT=ROOT/'data/coronary-healthy-validation'/ (sys.argv[1] if len(sys.argv)==2 else 'tetra-voxel-links-v3')
assert OUT.parent == ROOT/'data/coronary-healthy-validation' and OUT.name.startswith('tetra-voxel-links-')

def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for block in iter(lambda:f.read(4*1024*1024),b''): h.update(block)
    return h.hexdigest()

def limits():
    resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3))
    resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
    resource.setrlimit(resource.RLIMIT_CPU,(180,181))

OUT.mkdir()
prep=json.loads((PREP/'preparation.json').read_text())
assert sha(PREP/'mesh.npz')==prep['output_sha256']['mesh.npz']
assert sha(PREP/'native-source.vtu')=='21d2c1f2a736b2780a54b3b920b54f9f50bf5998958c4bfa357b7ec9b95e3b8d'
ports=prep['ports']
assert sorted(p['label'] for p in ports)==list(range(2,28))
with np.load(PREP/'mesh.npz') as data:
    faces=data['boundary_faces']; labels=data['boundary_labels']
    assert faces.shape==(221382,3) and labels.shape==(221382,)
    assert np.all(faces[:,0]<faces[:,1]) and np.all(faces[:,1]<faces[:,2])
    keys=np.lexsort((faces[:,2],faces[:,1],faces[:,0]))
    assert np.array_equal(keys,np.arange(len(faces)))
    assert np.unique(faces,axis=0).shape[0]==len(faces)
    assert set(np.unique(labels))==set(range(1,28))
    for port in ports: assert np.count_nonzero(labels==port['label'])==port['faces']
    records=np.column_stack((faces,labels)).astype('<u4')
    (OUT/'face-labels.u32').write_bytes(records.tobytes())
exe=ROOT/'target/release/examples/tetra_voxel_link_reference'
shutil.copy2(exe,OUT/'tetra_voxel_link_reference')
for src in [ROOT/'crates/hemo-geom/src/spatial.rs',ROOT/'crates/hemo-geom/src/voxel_links.rs',ROOT/'crates/hemo-geom/src/voxel_map.rs',ROOT/'crates/hemo-fields/examples/tetra_voxel_link_reference.rs',Path(__file__)]:
    dst=OUT/'sources'/src.relative_to(ROOT);dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src,dst)
start=time.monotonic()
with (OUT/'stdout').open('wb') as stdout, (OUT/'stderr').open('wb') as stderr:
    try:
        p=subprocess.run([str(OUT/'tetra_voxel_link_reference'),str(PREP/'native-source.vtu'),str(OUT/'face-labels.u32'),str(OUT/'data')],stdout=stdout,stderr=stderr,timeout=180,preexec_fn=limits)
        status={'exit_code':p.returncode,'timeout':False}
    except subprocess.TimeoutExpired:
        status={'exit_code':None,'timeout':True}
status.update({'wall_seconds':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'limits':{'address_space_bytes':6*1024**3,'file_bytes':100*1024**2,'timeout_seconds':180},'inputs':{str(p.relative_to(ROOT)):sha(p) for p in [PREP/'mesh.npz',PREP/'native-source.vtu',PREP/'preparation.json',OUT/'face-labels.u32',OUT/'tetra_voxel_link_reference']},'ports':ports})
if status['exit_code']==0:
    old=ROOT/'data/coronary-healthy-validation/tetra-voxel-study-v2/data/grid-48/mask.u8'
    status['mask_matches_previous']=sha(old)==sha(OUT/'data/mask.u8')
    status['outputs']={p.name:sha(p) for p in (OUT/'data').iterdir()}
(OUT/'run.json').write_text(json.dumps(status,indent=2)+'\n')
print(json.dumps({'status':status['exit_code'],'timeout':status['timeout'],'mask_matches_previous':status.get('mask_matches_previous'),'wall_seconds':status['wall_seconds']}),flush=True)
if status['exit_code']!=0 or not status.get('mask_matches_previous'): raise SystemExit(1)
