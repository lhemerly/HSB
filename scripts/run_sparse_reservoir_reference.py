#!/usr/bin/env python3
"""Run the fixed compact reservoir cases against a pre-frozen reference."""
import json
import os
import shutil
import sys
from pathlib import Path
from sparse_reservoir_limited import FREE, OUTPUT, RSS, WALL, run, sha

ROOT=Path(__file__).resolve().parents[1]
CASES=((8,91),(16,363),(32,1450),(16,726),(16,1452))
FIXED=['Cargo.toml','Cargo.lock','docs/sparse-reservoir-reference-plan.md','scripts/reference_sparse_reservoir.py',
       'scripts/reference_pressure_reservoir.py','scripts/validate_synthetic_shunt.py','scripts/sparse_reservoir_limited.py',
       'scripts/audit_sparse_reservoir_reference.py','scripts/run_sparse_reservoir_reference.py']
CRATES=['hemo-core','hemo-geom','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling','hemo-mechanics']
def save(out,record):
    p=out/'run.json.tmp';p.write_text(json.dumps(record,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
def main():
    if len(sys.argv)!=3:raise ValueError('usage: run_sparse_reservoir_reference.py FROZEN_REFERENCE_DIR NEW_RUN_DIR')
    reference,out=map(lambda x:Path(x).resolve(),sys.argv[1:]);out.mkdir()
    ref=json.loads((reference/'reference.json').read_text());process=json.loads((reference/'reference.process.json').read_text())
    if not ref['passed'] or process['exit_code']!=0 or process['stop_reason'] is not None or process['wall_seconds']>WALL or process['peak_rss_kib']>RSS or process['output_bytes']>OUTPUT:
        raise ValueError('reference failed or exceeded resources')
    if sha(ROOT/'scripts/reference_sparse_reservoir.py')!=ref['reference_script_sha256'] or sha(ROOT/'scripts/reference_pressure_reservoir.py')!=ref['rk4_script_sha256']:
        raise ValueError('reference source differs')
    for stream in ('stdout','stderr'):
        if sha(reference/f'reference.{stream}')!=process[stream+'_sha256']:raise ValueError('reference log')
    shutil.copyfile(reference/'reference.json',out/'reference.json')
    for name in ('reference.process.json','reference.stdout','reference.stderr'):shutil.copyfile(reference/name,out/name)
    sources=set(FIXED)
    for crate in CRATES:
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):sources.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(sources):
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);hashes[name]=sha(dst)
    shutil.copyfile(ROOT/'target/release/examples/sparse_reservoir_reference',out/'binary');os.chmod(out/'binary',0o755)
    record={'schema':'sparse-reservoir-reference-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),
            'reference_sha256':sha(out/'reference.json'),'reference_process_sha256':sha(out/'reference.process.json'),
            'limits':{'wall_seconds':WALL,'rss_kib':RSS,'output_bytes':OUTPUT,'free_bytes':FREE},'jobs':{}}
    save(out,record)
    for n,steps in CASES:
        tag=f'n{n}-{steps}';row=run(out,tag,[str(out/'binary'),str(n),str(steps),str(out/tag)])
        record['jobs'][tag]=row;save(out,record)
        print(f'{tag}: exit {row["exit_code"]}, limit {row["stop_reason"]}',flush=True)
    row=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_sparse_reservoir_reference.py'),str(out),str(out/'audit.json')]);record['audit_process']=row
    if row['exit_code']!=0 or row['stop_reason'] is not None:record['status']='audit_failed';save(out,record);return 1
    audit=json.loads((out/'audit.json').read_text());record['audit_sha256']=sha(out/'audit.json');record['scientific_passed']=audit['scientific_passed']
    record['source_integrity']='passed' if all(sha(ROOT/name)==h for name,h in hashes.items()) else 'failed'
    record['status']='completed' if record['source_integrity']=='passed' else 'source_changed';save(out,record)
    print('audit passed; scientific gates '+str(audit['scientific_passed']),flush=True)
    return 0 if record['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
