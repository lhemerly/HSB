#!/usr/bin/env python3
"""Qualify a wavefront reference, then run bounded coupled vessel cases."""
import json,os,shutil,sys,time
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1];VALIDATION=ROOT.parent/'validation'
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic()
    failed=VALIDATION/'inertial-network-wavefront-reference-v1';pre=VALIDATION/'inertial-network-wavefront-laplace-preflight-v1';preaudit=VALIDATION/'inertial-network-wavefront-laplace-audit-v1'
    assert json.loads((failed/'reference.json').read_text())['status']=='failed';assert json.loads((pre/'reference.json').read_text())['status']=='qualified';assert json.loads((preaudit/'audit.json').read_text())['status']=='passed'
    short=VALIDATION/'inertial-network-reference-campaign-v2';shortverify=VALIDATION/'inertial-network-reference-verification-v2/verification.json';old=json.loads(shortverify.read_text());assert old['scientific_status']=='passed' and old['cases']['case-16']==sha(short/'case-16/case.json')
    names={'Cargo.toml','Cargo.lock','docs/inertial-network-wavefront-plan.md','docs/inertial-network-wavefront-laplace-plan.md','scripts/sparse_reservoir_limited.py','scripts/reference_inertial_network_wavefront.py','scripts/reference_inertial_network_wavefront_laplace.py','scripts/audit_inertial_network_wavefront_laplace.py','scripts/audit_inertial_network_wavefront_comparison.py','scripts/run_inertial_network_wavefront.py'}
    for crate in ('hemo-core','hemo-geom','hemo-fields','hemo-mechanics','hemo-solver-0d','hemo-solver-1d','hemo-coupling'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        p=out/'sources'/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,p);hashes[name]=sha(p)
    inputs=[(failed/'reference.json','failed-staggered.json'),(failed/'reference.process.json','failed-staggered.process.json'),(pre/'reference.json','preflight-reference.json'),(pre/'reference.process.json','preflight-reference.process.json'),(preaudit/'audit.json','preflight-audit.json'),(preaudit/'audit.process.json','preflight-audit.process.json'),(short/'case-16/case.json','baseline-case.json'),(shortverify,'baseline-verification.json')]
    for src,name in inputs:shutil.copyfile(src,out/name)
    shutil.copyfile(ROOT/'target/release/examples/inertial_network_wavefront',out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'inertial-network-wavefront-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'inputs':{name:sha(out/name) for _,name in inputs},'processes':{}}
    def save():p=out/'run.json.tmp';p.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
    save()
    for tag,command in [('reference',[sys.executable,str(ROOT/'scripts/reference_inertial_network_wavefront_laplace.py'),str(out/'reference.json')]),('reference-audit',[sys.executable,str(ROOT/'scripts/audit_inertial_network_wavefront_laplace.py'),str(out/'reference.json'),str(out/'reference-audit.json')])]:
        row=run(out,tag,command);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='reference_failed';save();return 1
    reference=json.loads((out/'reference.json').read_text());audit=json.loads((out/'reference-audit.json').read_text());assert reference['status']=='qualified' and audit['status']=='passed'
    assert reference['runs']==json.loads((out/'preflight-reference.json').read_text())['runs']
    for n in (16,32,64,128):
        tag=f'case-{n}';row=run(out,tag,[str(out/'binary'),str(n),str(out/tag)]);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='production_failed';save();return 1
    row=run(out,'comparison',[sys.executable,str(ROOT/'scripts/audit_inertial_network_wavefront_comparison.py'),str(out),str(out/'comparison.json')]);rec['processes']['comparison']=row
    if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='audit_failed';save();return 1
    audit=json.loads((out/'comparison.json').read_text());rec['scientific_status']=audit['scientific_status'];rec['case_sha256']={f'case-{n}':sha(out/f'case-{n}/case.json') for n in (16,32,64,128)};rec['reference_sha256']=sha(out/'reference.json');rec['reference_audit_sha256']=sha(out/'reference-audit.json');rec['comparison_sha256']=sha(out/'comparison.json');rec['source_integrity']=all(sha(ROOT/name)==h for name,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start
    rec['status']='completed' if rec['source_integrity'] and audit['audit_integrity']=='passed' else 'failed';save()
    print(json.dumps({'status':rec['status'],'scientific_status':rec['scientific_status'],'checks':audit['checks'],'errors':[{k:c[k] for k in ('cells','maximum_pressure_error','maximum_port_flow_error','maximum_wall_displacement_error','maximum_midpoint_flow_error')} for c in audit['cases']],'successive_port_differences':audit['successive_port_differences'],'successive_midpoint_differences':audit['successive_midpoint_differences']}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
