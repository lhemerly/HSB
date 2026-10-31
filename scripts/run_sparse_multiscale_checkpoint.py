#!/usr/bin/env python3
"""Run bounded separate-process compact checkpoint replays."""
import json
import os
import shutil
import sys
from pathlib import Path
from sparse_reservoir_limited import FREE, OUTPUT, RSS, WALL, run, sha

ROOT=Path(__file__).resolve().parents[1]
CRATES=['hemo-core','hemo-geom','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling','hemo-mechanics']
FIXED=['Cargo.toml','Cargo.lock','docs/sparse-multiscale-checkpoint-plan.md','scripts/sparse_reservoir_limited.py','scripts/audit_sparse_multiscale_checkpoint.py','scripts/run_sparse_multiscale_checkpoint.py']
def save(out,obj):
    p=out/'run.json.tmp';p.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
def main():
    if len(sys.argv)!=2:raise ValueError('usage: run_sparse_multiscale_checkpoint.py NEW_DIRECTORY')
    out=Path(sys.argv[1]).resolve();out.mkdir();sources=set(FIXED)
    for crate in CRATES:
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):sources.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(sources):
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);hashes[name]=sha(dst)
    shutil.copyfile(ROOT/'target/release/examples/sparse_multiscale_checkpoint',out/'binary');os.chmod(out/'binary',0o755)
    record={'schema':'sparse-multiscale-checkpoint-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),
            'limits':{'wall_seconds':WALL,'rss_kib':RSS,'output_bytes':OUTPUT,'free_bytes':FREE},'jobs':{}}
    save(out,record)
    for mode in ('legacy','corrected'):
        for action in ('write','read'):
            tag=mode+'-'+action;directory=out/(mode+('-writer' if action=='write' else '-reader'))
            row=run(out,tag,[str(out/'binary'),action,mode,str(out/(mode+'.checkpoint')),str(directory)]);record['jobs'][tag]=row;save(out,record)
            if row['exit_code']!=0 or row['stop_reason'] is not None:record['status']='failed';save(out,record);return 1
            print(tag+' complete',flush=True)
    row=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_sparse_multiscale_checkpoint.py'),str(out),str(out/'audit.json')]);record['jobs']['audit']=row
    if row['exit_code']!=0 or row['stop_reason'] is not None:record['status']='audit_failed';save(out,record);return 1
    audit=json.loads((out/'audit.json').read_text());record['audit_sha256']=sha(out/'audit.json')
    if audit['status']!='passed':record['status']='audit_failed';save(out,record);return 1
    record['source_integrity']='passed' if all(sha(ROOT/name)==digest for name,digest in hashes.items()) else 'failed'
    record['status']='completed' if record['source_integrity']=='passed' else 'source_changed';save(out,record)
    print('independent envelope audit complete',flush=True);return int(record['status']!='completed')
if __name__=='__main__':raise SystemExit(main())
