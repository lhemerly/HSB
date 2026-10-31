#!/usr/bin/env python3
"""Bounded paired synthetic coupling replay with independently checked preview."""
import json,os,shutil,sys,time
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
CRATES=['hemo-core','hemo-geom','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling','hemo-mechanics']
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic()
    names={'Cargo.toml','Cargo.lock','docs/sparse-transfer-preview-plan.md','scripts/sparse_reservoir_limited.py','scripts/audit_sparse_transfer_preview.py','scripts/run_sparse_transfer_preview.py'}
    for crate in CRATES:
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    sources={}
    for name in sorted(names):
        target=out/'sources'/name;target.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,target);sources[name]=sha(target)
    shutil.copyfile(ROOT/'target/release/examples/sparse_transfer_preview',out/'binary');os.chmod(out/'binary',0o755)
    result={'schema':'sparse-transfer-preview-run-v1','status':'running','source_sha256':sources,'binary_sha256':sha(out/'binary'),'processes':{}}
    def save():
        p=out/'run.json.tmp';p.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
    save()
    for i in range(1,4):
        for mode in ('two','preview'):
            tag=f'{mode}-{i}';job=run(out,tag,[str(out/'binary'),mode,str(out/tag)]);result['processes'][tag]=job;save()
            if job['exit_code']!=0 or job['stop_reason'] is not None:result['status']='failed';save();return 1
    job=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_sparse_transfer_preview.py'),str(out),str(out/'audit.json')]);result['processes']['audit']=job
    if job['exit_code']!=0 or job['stop_reason'] is not None:result['status']='audit_failed';save();return 1
    result['source_integrity']=all(sha(ROOT/p)==digest for p,digest in sources.items());result['audit_sha256']=sha(out/'audit.json');result['elapsed_seconds']=time.monotonic()-start
    result['status']='completed' if result['source_integrity'] and json.loads((out/'audit.json').read_text())['status']=='passed' else 'failed';save()
    print(json.dumps({'status':result['status'],'audit':json.loads((out/'audit.json').read_text())}),flush=True)
    return 0 if result['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
