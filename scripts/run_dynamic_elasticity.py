#!/usr/bin/env python3
"""Run bounded dynamic elasticity fixture and independent dense audit."""
import json,os,shutil,sys,time
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic()
    names={'Cargo.toml','Cargo.lock','docs/dynamic-elasticity-plan.md','scripts/sparse_reservoir_limited.py','scripts/audit_dynamic_elasticity.py','scripts/run_dynamic_elasticity.py','crates/hemo-coupling/Cargo.toml','crates/hemo-coupling/src/surface_transfer.rs','crates/hemo-coupling/tests/surface_transfer.rs'}
    for crate in ('hemo-core','hemo-geom','hemo-mechanics'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        p=out/'sources'/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,p);hashes[name]=sha(p)
    shutil.copyfile(ROOT/'target/release/examples/dynamic_reference',out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'dynamic-elasticity-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'processes':{}}
    def save():
        p=out/'run.json.tmp';p.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
    save()
    for tag in ('fixture-a','fixture-b'):
        row=run(out,tag,[str(out/'binary'),str(out/tag)]);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='failed';save();return 1
    rec['exact_repeat']=sha(out/'fixture-a/case.json')==sha(out/'fixture-b/case.json');rec['case_sha256']=sha(out/'fixture-a/case.json')
    row=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_dynamic_elasticity.py'),str(out/'fixture-a/case.json'),str(out/'audit.json')]);rec['processes']['audit']=row
    if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='audit_failed';save();return 1
    rec['audit_sha256']=sha(out/'audit.json');rec['source_integrity']=all(sha(ROOT/name)==h for name,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start
    rec['status']='completed' if rec['exact_repeat'] and rec['source_integrity'] and json.loads((out/'audit.json').read_text())['status']=='passed' else 'failed';save()
    print(json.dumps({'status':rec['status'],'audit':json.loads((out/'audit.json').read_text())}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
