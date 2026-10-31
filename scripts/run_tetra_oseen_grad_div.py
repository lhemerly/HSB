#!/usr/bin/env python3
"""Bounded manufactured convection campaign, preserved controls and audit."""
import json,os,shutil,sys,time
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1];OLD=ROOT.parent/'validation/tetra-stokes-manufactured-v2';MINI=ROOT.parent/'validation/tetra-stokes-mini-v3';OSEEN=ROOT.parent/'validation/tetra-oseen-v2'
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic();old=json.loads((OLD/'run.json').read_text());mini=json.loads((MINI/'run.json').read_text());assert old['status']=='completed' and old['scientific_status']=='failed' and mini['status']=='completed' and mini['scientific_status']=='passed';assert old['case_sha256']['case-2']==sha(OLD/'case-2.json') and mini['case_sha256']['case-2']==sha(MINI/'case-2.json');oseen=json.loads((OSEEN/'run.json').read_text());assert oseen['status']=='completed' and oseen['scientific_status']=='failed' and oseen['outputs']['case-2.json']==sha(OSEEN/'case-2.json')
    names={'Cargo.toml','Cargo.lock','docs/tetra-oseen-grad-div-plan.md','scripts/sparse_reservoir_limited.py','scripts/audit_tetra_oseen_grad_div.py','scripts/audit_tetra_oseen_volume.py','scripts/run_tetra_oseen_grad_div.py'}
    for crate in ('hemo-core','hemo-geom','hemo-solver-3d'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix in ('.rs','.wgsl') or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);hashes[name]=sha(dst)
    inputs=[(OLD/'run.json','previous-run.json'),(OLD/'case-2.json','previous-case-2.json'),(MINI/'run.json','previous-mini-run.json'),(MINI/'case-2.json','previous-mini-2.json'),(OSEEN/'run.json','previous-oseen-run.json'),(OSEEN/'case-2.json','previous-oseen-2.json')]
    for src,dst in inputs:shutil.copyfile(src,out/dst)
    for src,dst in [('tetra_oseen_grad_div','binary'),('tetra_oseen_manufactured','control-oseen-binary'),('tetra_stokes_manufactured','control-binary'),('tetra_stokes_mini_manufactured','control-mini-binary')]:shutil.copyfile(ROOT/'target/release/examples'/src,out/dst);os.chmod(out/dst,0o755)
    rec={'schema':'tetra-oseen-grad-div-run-v1','status':'running','source_sha256':hashes,'binaries':{n:sha(out/n) for n in ('binary','control-binary','control-mini-binary','control-oseen-binary')},'inputs':{dst:sha(out/dst) for _,dst in inputs},'processes':{}}
    def save():
        tmp=out/'run.json.tmp';tmp.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');tmp.replace(out/'run.json')
    save()
    commands=[('control-oseen-2',[str(out/'control-oseen-binary'),'2',str(out/'control-oseen-2.json')]),('control-2',[str(out/'control-binary'),'2',str(out/'control-2.json')]),('control-mini-2',[str(out/'control-mini-binary'),'2',str(out/'control-mini-2.json')])]+[(f'case-{n}',[str(out/'binary'),str(n),str(out/f'case-{n}.json')]) for n in (2,3,4)]+[('audit',[sys.executable,str(ROOT/'scripts/audit_tetra_oseen_grad_div.py'),str(out),str(out/'audit.json')])]
    for tag,cmd in commands:
        row=run(out,tag,cmd);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']=tag+'_failed';save();return 1
    audit=json.loads((out/'audit.json').read_text());rec['scientific_status']=audit['scientific_status'];rec['outputs']={f'{tag}.json':sha(out/f'{tag}.json') for tag in ('case-2','case-3','case-4','control-2','control-mini-2','control-oseen-2','audit')};rec['source_integrity']=all(sha(ROOT/n)==h for n,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start;rec['status']='completed' if audit['audit_integrity']=='passed' and rec['source_integrity'] else 'failed';save();print(json.dumps({'status':rec['status'],'audit':audit}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
