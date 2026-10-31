#!/usr/bin/env python3
"""Run the predeclared bounded limited-flux wavefront comparison."""
import json, os, shutil, sys, time
from pathlib import Path
from sparse_reservoir_limited import run, sha
ROOT=Path(__file__).resolve().parents[1]
PREVIOUS=ROOT.parent/'validation/inertial-network-wavefront-limited-campaign-v2'
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic()
    prior=json.loads((PREVIOUS/'run.json').read_text());audit=json.loads((PREVIOUS/'audit.json').read_text())
    assert prior['status']=='completed' and prior['scientific_status']=='failed' and audit['scientific_status']=='failed' and prior['audit_sha256']==sha(PREVIOUS/'audit.json')
    assert prior['case_sha256']['case-128']==sha(PREVIOUS/'case-128/case.json')
    assert prior['inputs']['reference.json']==sha(PREVIOUS/'reference.json') and prior['inputs']['reference-audit.json']==sha(PREVIOUS/'reference-audit.json')
    names={'Cargo.toml','Cargo.lock','docs/inertial-network-mc-plan.md','scripts/sparse_reservoir_limited.py','scripts/reference_inertial_network_wavefront_laplace.py','scripts/audit_inertial_network_wavefront_mc.py','scripts/run_inertial_network_wavefront_mc.py'}
    for crate in ('hemo-core','hemo-geom','hemo-fields','hemo-mechanics','hemo-solver-0d','hemo-solver-1d','hemo-coupling'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        p=out/'sources'/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,p);hashes[name]=sha(p)
    inputs=[('reference.json','reference.json'),('reference-audit.json','reference-audit.json'),('audit.json','previous-audit.json'),('run.json','previous-run.json'),('case-128/case.json','previous-case-128.json')]
    for src,dest in inputs:shutil.copyfile(PREVIOUS/src,out/dest)
    shutil.copyfile(ROOT/'target/release/examples/inertial_network_wavefront_mc',out/'binary');os.chmod(out/'binary',0o755)
    shutil.copyfile(ROOT/'target/release/examples/inertial_network_wavefront_limited',out/'control-binary');os.chmod(out/'control-binary',0o755)
    rec={'schema':'inertial-network-wavefront-mc-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'control_binary_sha256':sha(out/'control-binary'),'inputs':{dest:sha(out/dest) for _,dest in inputs},'processes':{}}
    def save():
        p=out/'run.json.tmp';p.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
    save()
    tag='control-128';row=run(out,tag,[str(out/'control-binary'),'128',str(out/tag)]);rec['processes'][tag]=row;save()
    if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='control_failed';save();return 1
    for n in (128,256,512):
        tag=f'case-{n}';row=run(out,tag,[str(out/'binary'),str(n),str(out/tag)]);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='production_failed';save();return 1
    row=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_inertial_network_wavefront_mc.py'),str(out),str(out/'audit.json')]);rec['processes']['audit']=row
    if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='audit_failed';save();return 1
    audit=json.loads((out/'audit.json').read_text());rec['scientific_status']=audit['scientific_status'];rec['case_sha256']={f'case-{n}':sha(out/f'case-{n}'/'case.json') for n in (128,256,512)};rec['control_sha256']=sha(out/'control-128/case.json');rec['audit_sha256']=sha(out/'audit.json');rec['source_integrity']=all(sha(ROOT/name)==h for name,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start
    rec['status']='completed' if rec['source_integrity'] and audit['audit_integrity']=='passed' else 'failed';save()
    print(json.dumps({'status':rec['status'],'scientific_status':rec['scientific_status'],'checks':audit['checks'],'comparison':audit['baseline_comparison'],'port_spatial_differences':audit['port_spatial_differences'],'midpoint_spatial_differences':audit['midpoint_spatial_differences']}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
