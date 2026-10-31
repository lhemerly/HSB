#!/usr/bin/env python3
"""Qualify the reference before running bounded coupled vessel comparisons."""
import json,os,shutil,sys,time
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1];VALIDATION=ROOT.parent/'validation'
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic()
    initial=json.loads((VALIDATION/'inertial-network-reference-preflight-v2/reference.json').read_text());assert initial['status']=='qualified'
    previous=VALIDATION/'inertial-network-v1';verification=VALIDATION/'inertial-network-verification-v1/verification.json';assert json.loads(verification.read_text())['status']=='passed'
    names={'Cargo.toml','Cargo.lock','docs/inertial-network-reference-plan.md','scripts/sparse_reservoir_limited.py','scripts/reference_inertial_network.py','scripts/audit_inertial_network_reference.py','scripts/run_inertial_network_reference.py'}
    for crate in ('hemo-core','hemo-geom','hemo-fields','hemo-mechanics','hemo-solver-0d','hemo-solver-1d','hemo-coupling'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        p=out/'sources'/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,p);hashes[name]=sha(p)
    for src,name in [(previous/'case-24/case.json','baseline-case.json'),(verification,'baseline-verification.json'),(VALIDATION/'inertial-network-reference-preflight-v1/reference.stderr','failed-reference.stderr'),(VALIDATION/'inertial-network-reference-preflight-v1/reference.process.json','failed-reference.process.json'),(VALIDATION/'inertial-network-reference-preflight-v2/reference.json','qualified-preflight.json'),(VALIDATION/'inertial-network-reference-campaign-v1/audit.stderr','failed-audit.stderr'),(VALIDATION/'inertial-network-reference-campaign-v1/audit.process.json','failed-audit.process.json')]:shutil.copyfile(src,out/name)
    shutil.copyfile(ROOT/'target/release/examples/inertial_network_spatial_reference',out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'inertial-network-reference-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'inputs':{name:sha(out/name) for name in ('baseline-case.json','baseline-verification.json','failed-reference.stderr','failed-reference.process.json','qualified-preflight.json','failed-audit.stderr','failed-audit.process.json')},'processes':{}}
    def save():
        p=out/'run.json.tmp';p.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
    save()
    row=run(out,'reference',[sys.executable,str(ROOT/'scripts/reference_inertial_network.py'),str(out/'reference.json')]);rec['processes']['reference']=row;save()
    if row['exit_code']!=0 or row['stop_reason'] is not None or json.loads((out/'reference.json').read_text())['status']!='qualified':rec['status']='reference_failed';save();return 1
    for n in (16,32,64,128):
        tag=f'case-{n}';row=run(out,tag,[str(out/'binary'),str(n),str(out/tag)]);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='production_failed';save();return 1
    row=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_inertial_network_reference.py'),str(out),str(out/'audit.json')]);rec['processes']['audit']=row
    if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='audit_failed';save();return 1
    audit=json.loads((out/'audit.json').read_text());rec['scientific_status']=audit['scientific_status'];rec['case_sha256']={f'case-{n}':sha(out/f'case-{n}/case.json') for n in (16,32,64,128)};rec['reference_sha256']=sha(out/'reference.json');rec['audit_sha256']=sha(out/'audit.json');rec['source_integrity']=all(sha(ROOT/name)==h for name,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start
    rec['status']='completed' if rec['source_integrity'] and audit['audit_integrity']=='passed' else 'failed';save()
    print(json.dumps({'status':rec['status'],'scientific_status':rec['scientific_status'],'checks':audit['checks']}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
