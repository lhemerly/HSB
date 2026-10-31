#!/usr/bin/env python3
"""Run the predeclared fine-grid wavefront follow-up, preserving prior failure."""
import json, os, shutil, sys, time
from pathlib import Path
from sparse_reservoir_limited import run, sha
ROOT=Path(__file__).resolve().parents[1]
PREVIOUS=ROOT.parent/'validation/inertial-network-wavefront-campaign-v1'
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic()
    prior=json.loads((PREVIOUS/'run.json').read_text());comparison=json.loads((PREVIOUS/'comparison.json').read_text())
    assert prior['status']=='completed' and prior['scientific_status']=='failed' and comparison['scientific_status']=='failed'
    assert prior['comparison_sha256']==sha(PREVIOUS/'comparison.json') and prior['case_sha256']['case-128']==sha(PREVIOUS/'case-128/case.json')
    assert prior['reference_sha256']==sha(PREVIOUS/'reference.json') and prior['reference_audit_sha256']==sha(PREVIOUS/'reference-audit.json')
    assert json.loads((PREVIOUS/'reference.json').read_text())['status']=='qualified' and json.loads((PREVIOUS/'reference-audit.json').read_text())['status']=='passed'
    names={'Cargo.toml','Cargo.lock','docs/inertial-network-wavefront-fine-plan.md','scripts/sparse_reservoir_limited.py','scripts/reference_inertial_network_wavefront_laplace.py','scripts/audit_inertial_network_wavefront_laplace.py','scripts/audit_inertial_network_wavefront_fine.py','scripts/run_inertial_network_wavefront_fine.py'}
    for crate in ('hemo-core','hemo-geom','hemo-fields','hemo-mechanics','hemo-solver-0d','hemo-solver-1d','hemo-coupling'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix=='.rs' or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        p=out/'sources'/name;p.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,p);hashes[name]=sha(p)
    inputs=[('reference.json','reference.json'),('reference-audit.json','reference-audit.json'),('comparison.json','previous-comparison.json'),('case-128/case.json','previous-128.json'),('run.json','previous-run.json'),('failed-staggered.json','failed-staggered.json')]
    for src,dest in inputs:shutil.copyfile(PREVIOUS/src,out/dest)
    shutil.copyfile(ROOT/'target/release/examples/inertial_network_wavefront_fine',out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'inertial-network-wavefront-fine-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'inputs':{dest:sha(out/dest) for _,dest in inputs},'processes':{}}
    def save():
        p=out/'run.json.tmp';p.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
    save()
    for mode,n in [('control',128),('fine',128),('fine',256),('fine',512)]:
        tag=f'{mode}-{n}';row=run(out,tag,[str(out/'binary'),mode,str(n),str(out/tag)]);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='production_failed';save();return 1
    row=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_inertial_network_wavefront_fine.py'),str(out),str(out/'audit.json')]);rec['processes']['audit']=row
    if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']='audit_failed';save();return 1
    audit=json.loads((out/'audit.json').read_text());rec['scientific_status']=audit['scientific_status'];rec['case_sha256']={tag:sha(out/tag/'case.json') for tag in ('control-128','fine-128','fine-256','fine-512')};rec['audit_sha256']=sha(out/'audit.json');rec['source_integrity']=all(sha(ROOT/name)==h for name,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start
    rec['status']='completed' if rec['source_integrity'] and audit['audit_integrity']=='passed' else 'failed';save()
    print(json.dumps({'status':rec['status'],'scientific_status':rec['scientific_status'],'checks':audit['checks'],'errors':[{k:c[k] for k in ('cells','maximum_pressure_error','maximum_port_flow_error','maximum_wall_displacement_error','maximum_midpoint_flow_error')} for c in audit['cases']],'port_spatial_differences':audit['port_spatial_differences'],'midpoint_spatial_differences':audit['midpoint_spatial_differences'],'timestep_differences':audit['timestep_differences']}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
