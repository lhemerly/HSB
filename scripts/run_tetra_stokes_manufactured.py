#!/usr/bin/env python3
"""Run bounded fixed manufactured Stokes comparison and independent audit."""
import json,os,shutil,sys,time
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic()
    names={'Cargo.toml','Cargo.lock','docs/tetra-stokes-plan.md','scripts/sparse_reservoir_limited.py','scripts/audit_tetra_stokes_manufactured.py','scripts/run_tetra_stokes_manufactured.py'}
    for crate in ('hemo-core','hemo-geom','hemo-solver-3d'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix in ('.rs','.wgsl') or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);hashes[name]=sha(dst)
    shutil.copyfile(ROOT/'target/release/examples/tetra_stokes_manufactured',out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'tetra-stokes-manufactured-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'processes':{}}
    def save():
        tmp=out/'run.json.tmp';tmp.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');tmp.replace(out/'run.json')
    save()
    for n in (2,3,4):
        tag=f'case-{n}';row=run(out,tag,[str(out/'binary'),str(n),str(out/f'{tag}.json')]);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='production_failed';save();return 1
    row=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_tetra_stokes_manufactured.py'),str(out),str(out/'audit.json')]);rec['processes']['audit']=row
    if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='audit_failed';save();return 1
    audit=json.loads((out/'audit.json').read_text());rec['scientific_status']=audit['scientific_status'];rec['case_sha256']={f'case-{n}':sha(out/f'case-{n}.json') for n in (2,3,4)};rec['audit_sha256']=sha(out/'audit.json');rec['source_integrity']=all(sha(ROOT/n)==h for n,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start;rec['status']='completed' if audit['audit_integrity']=='passed' and rec['source_integrity'] else 'failed';save();print(json.dumps({'status':rec['status'],'audit':audit}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
