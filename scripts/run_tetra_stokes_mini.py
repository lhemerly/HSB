#!/usr/bin/env python3
"""Run fixed MINI experiment, exact old control and full-system audit."""
import json,os,shutil,sys,time
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1];PREVIOUS=ROOT.parent/'validation/tetra-stokes-manufactured-v2'
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic();prior=json.loads((PREVIOUS/'run.json').read_text());assert prior['status']=='completed' and prior['scientific_status']=='failed' and prior['case_sha256']['case-2']==sha(PREVIOUS/'case-2.json') and prior['audit_sha256']==sha(PREVIOUS/'audit.json')
    names={'Cargo.toml','Cargo.lock','docs/tetra-stokes-mini-plan.md','scripts/sparse_reservoir_limited.py','scripts/audit_tetra_stokes_mini.py','scripts/run_tetra_stokes_mini.py'}
    for crate in ('hemo-core','hemo-geom','hemo-solver-3d'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix in ('.rs','.wgsl') or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);hashes[name]=sha(dst)
    for src,dst in [('run.json','previous-run.json'),('audit.json','previous-audit.json'),('case-2.json','previous-case-2.json')]:shutil.copyfile(PREVIOUS/src,out/dst)
    for src,dst in [('tetra_stokes_mini_manufactured','binary'),('tetra_stokes_manufactured','control-binary')]:shutil.copyfile(ROOT/'target/release/examples'/src,out/dst);os.chmod(out/dst,0o755)
    rec={'schema':'tetra-stokes-mini-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'control_binary_sha256':sha(out/'control-binary'),'inputs':{n:sha(out/n) for n in ('previous-run.json','previous-audit.json','previous-case-2.json')},'processes':{}}
    def save():
        tmp=out/'run.json.tmp';tmp.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');tmp.replace(out/'run.json')
    save()
    commands=[('control-2',[str(out/'control-binary'),'2',str(out/'control-2.json')])]+[(f'case-{n}',[str(out/'binary'),str(n),str(out/f'case-{n}.json')]) for n in (2,3,4)]+[('audit',[sys.executable,str(ROOT/'scripts/audit_tetra_stokes_mini.py'),str(out),str(out/'audit.json')])]
    for tag,cmd in commands:
        row=run(out,tag,cmd);rec['processes'][tag]=row;save()
        if row['exit_code']!=0 or row['stop_reason'] is not None:rec['status']=tag+'_failed';save();return 1
    audit=json.loads((out/'audit.json').read_text());rec['scientific_status']=audit['scientific_status'];rec['case_sha256']={f'case-{n}':sha(out/f'case-{n}.json') for n in (2,3,4)};rec['control_sha256']=sha(out/'control-2.json');rec['audit_sha256']=sha(out/'audit.json');rec['source_integrity']=all(sha(ROOT/n)==h for n,h in hashes.items());rec['elapsed_seconds']=time.monotonic()-start;rec['status']='completed' if audit['audit_integrity']=='passed' and rec['source_integrity'] else 'failed';save();print(json.dumps({'status':rec['status'],'audit':audit}),flush=True);return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
