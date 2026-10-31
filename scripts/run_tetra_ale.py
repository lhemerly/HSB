#!/usr/bin/env python3
"""Run a bounded ALE fixture and independent audit with source snapshots."""
import json,os,shutil,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1];VALIDATION=ROOT.parent/'validation'
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir()
    prior={'p2':VALIDATION/'tetra-p2-v3/run.json','duct':VALIDATION/'tetra-p2-duct-v1/run.json','multiscale':VALIDATION/'tetra-p2-multiscale-v1/run.json'}
    assert json.loads(prior['p2'].read_text())['scientific_status']=='passed' and json.loads(prior['duct'].read_text())['scientific_status']=='failed' and json.loads(prior['multiscale'].read_text())['default_high_pressure']=='second_step_resource_limit'
    for key,path in prior.items():shutil.copyfile(path,out/f'prior-{key}.json')
    names={'Cargo.toml','Cargo.lock','docs/tetra-ale-plan.md','scripts/sparse_reservoir_limited.py','scripts/audit_tetra_oseen_volume.py','scripts/audit_tetra_p2.py','scripts/audit_tetra_p2_duct.py','scripts/audit_tetra_ale.py','scripts/run_tetra_ale.py'}
    for crate in ('hemo-core','hemo-geom','hemo-solver-3d'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix in ('.rs','.wgsl') or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        dest=out/'sources'/name;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dest);hashes[name]=sha(dest)
    shutil.copyfile(ROOT/'target/release/examples/tetra_ale_fixture',out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'tetra-ale-run-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'prior_sha256':{k:sha(out/f'prior-{k}.json') for k in prior},'processes':{}}
    def save():
        tmp=out/'run.json.tmp';tmp.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');tmp.replace(out/'run.json')
    save()
    for tag,cmd in [('fixture',[str(out/'binary'),str(out/'fixture.json')]),('audit',[sys.executable,str(ROOT/'scripts/audit_tetra_ale.py'),str(out/'fixture.json'),str(out/'audit.json')])]:
        rec['processes'][tag]=run(out,tag,cmd);save()
        if rec['processes'][tag]['exit_code']!=0 or rec['processes'][tag]['stop_reason'] is not None:rec['status']=tag+'_failed';save();return 1
    audit=json.loads((out/'audit.json').read_text());rec['scientific_status']=audit['status'];rec['outputs']={n:sha(out/n) for n in ('fixture.json','audit.json')};rec['source_integrity']=all(sha(ROOT/n)==h for n,h in hashes.items());rec['status']='completed' if rec['source_integrity'] else 'failed';save();print(json.dumps({'status':rec['status'],'audit':audit}));return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
