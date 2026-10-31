#!/usr/bin/env python3
"""Record bounded default/restart and temporal P2 multiscale checks."""
import json,os,shutil,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    binary=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir()
    names={'Cargo.toml','Cargo.lock','docs/tetra-p2-multiscale-plan.md','scripts/sparse_reservoir_limited.py','scripts/run_p2_multiscale_checks.py'}
    for crate in ('hemo-core','hemo-geom','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):
        for p in (ROOT/'crates'/crate).rglob('*'):
            if p.is_file() and (p.suffix in ('.rs','.wgsl') or p.name=='Cargo.toml'):names.add(str(p.relative_to(ROOT)))
    hashes={}
    for name in sorted(names):
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);hashes[name]=sha(dst)
    shutil.copyfile(binary,out/'binary');os.chmod(out/'binary',0o755)
    rec={'schema':'p2-multiscale-checks-v1','status':'running','source_sha256':hashes,'binary_sha256':sha(out/'binary'),'processes':{}}
    def save():
        tmp=out/'run.json.tmp';tmp.write_text(json.dumps(rec,indent=2,allow_nan=False)+'\n');tmp.replace(out/'run.json')
    save()
    commands={'default':[str(out/'binary'),'p2_multiscale_reversal_nonzero_advection_and_independent_replays','--nocapture'],
              'restart':[str(out/'binary'),'p2_multiscale_high_pressure_larger_restart_experiment','--ignored','--nocapture'],
              'refinement':[str(out/'binary'),'p2_multiscale_lagged_time_refinement_at_intermediate_pressure_difference','--nocapture']}
    for tag,cmd in commands.items():
        rec['processes'][tag]=run(out,tag,cmd);save()
        if rec['processes'][tag]['exit_code']!=0 or rec['processes'][tag]['stop_reason'] is not None:rec['status']=tag+'_failed';save();return 1
    text=(out/'default.stderr').read_text();restart=(out/'restart.stderr').read_text();assert 'high-pressure lagged second step exceeded tetra GMRES iterations' in text and 'restart-128 second step: passed' in restart
    rec['default_high_pressure']='second_step_resource_limit';rec['restart_128']='two_steps_passed';rec['source_integrity']=all(sha(ROOT/n)==h for n,h in hashes.items());rec['status']='completed' if rec['source_integrity'] else 'failed';save();print(json.dumps({'status':rec['status'],'default_high_pressure':rec['default_high_pressure'],'restart_128':rec['restart_128']}));return 0 if rec['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
