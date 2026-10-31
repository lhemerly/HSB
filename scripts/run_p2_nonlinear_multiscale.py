#!/usr/bin/env python3
"""Record bounded nonlinear multiscale replays and temporal comparison."""
import json,os,shutil,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1];PRIOR=ROOT.parent/'validation/tetra-p2-multiscale-v1/run.json'
def main():
    binary=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir();prior=json.loads(PRIOR.read_text());assert prior['default_high_pressure']=='second_step_resource_limit';shutil.copyfile(PRIOR,out/'prior-run.json')
    names={'Cargo.toml','Cargo.lock','docs/tetra-p2-nonlinear-multiscale-plan.md','scripts/sparse_reservoir_limited.py','scripts/run_p2_nonlinear_multiscale.py'}
    for crate in ('hemo-core','hemo-geom','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix in ('.rs','.wgsl') or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);hashes[name]=sha(dst)
    shutil.copyfile(binary,out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'p2-nonlinear-multiscale-checks-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'prior_sha256':sha(out/'prior-run.json'),'processes':{}}
    def save():
        tmp=out/'run.json.tmp';tmp.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');tmp.replace(out/'run.json')
    save()
    commands={'nonlinear':[str(out/'binary'),'p2_nonlinear_multiscale_replays_and_rolls_back','--nocapture'],
              'refinement':[str(out/'binary'),'p2_nonlinear_multiscale_time_refinement_experiment','--ignored','--nocapture'],
              'lagged_regression':[str(out/'binary'),'p2_multiscale_reversal_nonzero_advection_and_independent_replays','--nocapture']}
    for tag,cmd in commands.items():
        rec['processes'][tag]=run(out,tag,cmd);save()
        if rec['processes'][tag]['exit_code']!=0 or rec['processes'][tag]['stop_reason'] is not None:rec['status']=tag+'_failed';save();return 1
    assert 'nonlinear pressure-flow second difference' in (out/'nonlinear.stderr').read_text()
    assert 'nonlinear P2 multiscale endpoint volume errors' in (out/'refinement.stderr').read_text()
    assert 'high-pressure lagged second step exceeded tetra GMRES iterations' in (out/'lagged_regression.stderr').read_text()
    rec['prior_default_high_pressure']='second_step_resource_limit';rec['source_integrity']=all(sha(ROOT/n)==h for n,h in hashes.items());rec['status']='completed' if rec['source_integrity'] else 'failed';save();print(json.dumps({'status':rec['status'],'prior_default_high_pressure':rec['prior_default_high_pressure']}));return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
