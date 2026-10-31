#!/usr/bin/env python3
"""Bounded release fixture and independent dense RT0 audit."""
import json,os,shutil,sys,time
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic()
    names={'Cargo.toml','Cargo.lock','docs/rt-face-velocity-plan.md','scripts/sparse_reservoir_limited.py','scripts/audit_rt_face_velocity.py','scripts/run_rt_face_velocity.py'}
    for crate in ('hemo-core','hemo-geom','hemo-fields'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);hashes[name]=sha(dst)
    shutil.copyfile(ROOT/'target/release/examples/rt_face_velocity_fixture',out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'rt-face-velocity-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'processes':{}}
    def save():
        tmp=out/'run.json.tmp';tmp.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');tmp.replace(out/'run.json')
    save()
    for tag,cmd in [('fixture',[str(out/'binary'),str(out/'fixture.json')]),('audit',[sys.executable,str(ROOT/'scripts/audit_rt_face_velocity.py'),str(out/'fixture.json'),str(out/'audit.json')])]:
        row=run(out,tag,cmd);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']=tag+'_failed';save();return 1
    audit=json.loads((out/'audit.json').read_text());rec['fixture_sha256']=sha(out/'fixture.json');rec['audit_sha256']=sha(out/'audit.json');rec['source_integrity']=all(sha(ROOT/n)==h for n,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start;rec['status']='completed' if audit['status']=='passed' and rec['source_integrity'] else 'failed';save();print(json.dumps({'status':rec['status'],'audit':audit}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
