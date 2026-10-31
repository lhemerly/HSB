#!/usr/bin/env python3
"""Run bounded sparse tetrahedral refinement against saved dense controls."""
import json,os,shutil,sys,time
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1];PRIOR=ROOT.parent/'validation/tetra-oseen-v2'
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic();old=json.loads((PRIOR/'run.json').read_text());assert old['status']=='completed' and old['scientific_status']=='failed'
    inputs=['run.json','audit.json','case-2.json','case-3.json','case-4.json'];(out/'baseline').mkdir()
    for name in inputs:
        if name!='run.json':assert old['outputs'][name]==sha(PRIOR/name)
        shutil.copyfile(PRIOR/name,out/'baseline'/name)
    names={'Cargo.toml','Cargo.lock','docs/tetra-oseen-sparse-plan.md','scripts/sparse_reservoir_limited.py','scripts/audit_tetra_oseen.py','scripts/audit_tetra_oseen_volume.py','scripts/audit_tetra_oseen_sparse.py','scripts/run_tetra_oseen_sparse.py'}
    for crate in ('hemo-core','hemo-geom','hemo-solver-3d'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix in ('.rs','.wgsl') or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);hashes[name]=sha(dst)
    shutil.copyfile(ROOT/'target/release/examples/tetra_oseen_sparse',out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'tetra-oseen-sparse-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'inputs':{n:sha(out/'baseline'/n) for n in inputs},'processes':{}}
    def save():
        tmp=out/'run.json.tmp';tmp.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');tmp.replace(out/'run.json')
    save()
    for n in (2,3,4,5,6):
        tag=f'case-{n}';row=run(out,tag,[str(out/'binary'),str(n),str(out/f'{tag}.json')]);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']=tag+'_failed';save();return 1
    row=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_tetra_oseen_sparse.py'),str(out),str(out/'audit.json'),str(out/'baseline')]);rec['processes']['audit']=row
    if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='audit_failed';save();return 1
    audit=json.loads((out/'audit.json').read_text());rec['scientific_status']=audit['scientific_status'];rec['outputs']={f'case-{n}.json':sha(out/f'case-{n}.json') for n in (2,3,4,5,6)};rec['outputs']['audit.json']=sha(out/'audit.json');rec['source_integrity']=all(sha(ROOT/n)==h for n,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start;rec['status']='completed' if audit['audit_integrity']=='passed' and rec['source_integrity'] else 'failed';save();print(json.dumps({'status':rec['status'],'audit':audit}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
