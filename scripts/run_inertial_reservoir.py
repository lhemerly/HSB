#!/usr/bin/env python3
"""Run bounded synthetic closed inertial-reservoir cases and independent audit."""
import json,os,shutil,sys,time
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic();names={'Cargo.toml','Cargo.lock','docs/inertial-reservoir-plan.md','scripts/sparse_reservoir_limited.py','scripts/audit_inertial_reservoir.py','scripts/run_inertial_reservoir.py'}
    for crate in ('hemo-core','hemo-geom','hemo-fields','hemo-mechanics','hemo-solver-0d','hemo-solver-1d','hemo-coupling'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        p=out/'sources'/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,p);hashes[name]=sha(p)
    shutil.copyfile(ROOT/'target/release/examples/inertial_reservoir_reference',out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'inertial-reservoir-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'processes':{}}
    def save():
        p=out/'run.json.tmp';p.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
    save()
    for kind,steps in [('single',25),('single',50),('single',100),('single',200),('multi',50)]:
        tag=f'{kind}-{steps}';row=run(out,tag,[str(out/'binary'),kind,str(steps),str(out/tag)]);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='failed';save();return 1
    row=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_inertial_reservoir.py'),str(out),str(out/'audit.json')]);rec['processes']['audit']=row
    if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='audit_failed';save();return 1
    rec['case_sha256']={tag:sha(out/tag/'case.json') for tag in ('single-25','single-50','single-100','single-200','multi-50')};rec['audit_sha256']=sha(out/'audit.json');rec['source_integrity']=all(sha(ROOT/name)==h for name,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start
    rec['status']='completed' if rec['source_integrity'] and json.loads((out/'audit.json').read_text())['status']=='passed' else 'failed';save()
    audit=json.loads((out/'audit.json').read_text());print(json.dumps({'status':rec['status'],'errors':audit['continuous_errors'],'ratios':audit['refinement_ratios'],'multi_maxima':audit['multi']['maximum']}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
