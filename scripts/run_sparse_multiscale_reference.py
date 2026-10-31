#!/usr/bin/env python3
"""Run fixed compact 3D/0D/1D cases against the prechecked linear reference."""
import json
import os
import shutil
import sys
from pathlib import Path
from sparse_reservoir_limited import FREE, OUTPUT, RSS, WALL, run, sha

ROOT=Path(__file__).resolve().parents[1]
CASES=((12,123),(24,492),(24,984),(24,1968))
FIXED=['Cargo.toml','Cargo.lock','docs/sparse-multiscale-reference-plan.md','docs/evidence/pressure-channel-circulation-wavefront-reference.json',
       'docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json','scripts/reference_sparse_multiscale.py','scripts/sparse_reservoir_limited.py',
       'scripts/reference_pressure_reservoir.py','scripts/audit_sparse_reservoir_reference.py','scripts/audit_sparse_multiscale_reference.py','scripts/run_sparse_multiscale_reference.py']
CRATES=['hemo-core','hemo-geom','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling','hemo-mechanics']
def save(out,record):
    p=out/'run.json.tmp';p.write_text(json.dumps(record,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
def main():
    if len(sys.argv)!=3:raise ValueError('usage: run_sparse_multiscale_reference.py REFERENCE_CHECK_DIR NEW_RUN_DIR')
    reference,out=map(lambda x:Path(x).resolve(),sys.argv[1:]);out.mkdir()
    check=json.loads((reference/'reference-check.json').read_text());process=json.loads((reference/'reference.process.json').read_text())
    refpath=ROOT/'docs/evidence/pressure-channel-circulation-wavefront-reference.json';oldpath=ROOT/'docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json';ref=json.loads(refpath.read_text())
    if not check['passed'] or not ref['passed'] or process['exit_code']!=0 or process['stop_reason'] is not None or process['wall_seconds']>WALL or process['peak_rss_kib']>RSS or process['output_bytes']>OUTPUT:
        raise ValueError('reference recheck failed or exceeded resources')
    if check['reference_sha256']!=sha(refpath) or check['historical_audit_sha256']!=sha(oldpath) or check['recheck_script_sha256']!=sha(ROOT/'scripts/reference_sparse_multiscale.py'):
        raise ValueError('reference identity')
    for stream in ('stdout','stderr'):
        if sha(reference/f'reference.{stream}')!=process[stream+'_sha256']:raise ValueError('reference process log')
    shutil.copyfile(refpath,out/'reference.json');shutil.copyfile(oldpath,out/'historical-audit.json')
    for name in ('reference-check.json','reference.process.json','reference.stdout','reference.stderr'):shutil.copyfile(reference/name,out/name)
    sources=set(FIXED)|set(ref['source_sha256'])
    for crate in CRATES:
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):sources.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(sources):
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);hashes[name]=sha(dst)
    shutil.copyfile(ROOT/'target/release/examples/sparse_multiscale_reference',out/'binary');os.chmod(out/'binary',0o755)
    record={'schema':'sparse-multiscale-reference-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),
            'reference_sha256':sha(out/'reference.json'),'reference_check_sha256':sha(out/'reference-check.json'),'historical_audit_sha256':sha(out/'historical-audit.json'),
            'reference_process_sha256':sha(out/'reference.process.json'),'limits':{'wall_seconds':WALL,'rss_kib':RSS,'output_bytes':OUTPUT,'free_bytes':FREE},'jobs':{}}
    save(out,record)
    for n,steps in CASES:
        tag=f'n{n}-{steps}';row=run(out,tag,[str(out/'binary'),str(n),str(steps),str(out/tag)]);record['jobs'][tag]=row;save(out,record)
        print(f'{tag}: exit {row["exit_code"]}, limit {row["stop_reason"]}',flush=True)
    audit=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_sparse_multiscale_reference.py'),str(out),str(out/'audit.json')]);record['audit_process']=audit
    if audit['exit_code']!=0 or audit['stop_reason'] is not None:record['status']='audit_failed';save(out,record);return 1
    checked=json.loads((out/'audit.json').read_text());record['audit_sha256']=sha(out/'audit.json');record['scientific_passed']=checked['scientific_passed']
    record['source_integrity']='passed' if all(sha(ROOT/name)==digest for name,digest in hashes.items()) else 'failed'
    record['status']='completed' if record['source_integrity']=='passed' else 'source_changed';save(out,record)
    print('audit passed; scientific gates '+str(checked['scientific_passed']),flush=True)
    return 0 if record['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
