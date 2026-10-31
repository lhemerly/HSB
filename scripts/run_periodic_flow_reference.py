#!/usr/bin/env python3
"""Run the predeclared periodic-flow fixture and independent audit with limits."""
import json, shutil, sys, time
from pathlib import Path
from sparse_reservoir_limited import run, sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    out=Path(sys.argv[1]).resolve();out.mkdir();start=time.monotonic()
    binary=out/'binary';shutil.copyfile(ROOT/'target/release/examples/periodic_flow_reference',binary);binary.chmod(0o500)
    selected=['Cargo.toml','Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/periodic_flow.rs','crates/hemo-solver-3d/src/periodic_pressure.rs','crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/examples/periodic_flow_reference.rs','crates/hemo-solver-3d/tests/periodic_flow.rs','scripts/audit_periodic_flow_reference.py','scripts/run_periodic_flow_reference.py','scripts/sparse_reservoir_limited.py','docs/periodic-spectral-flow-plan.md']
    sources={p:sha(ROOT/p) for p in selected}
    processes={}
    for kind,n,steps,tag in [('tg',12,16,'tg-16'),('tg',12,32,'tg-32'),('tg',12,64,'tg-64'),('shear',12,32,'shear-12'),('shear',24,64,'shear-24')]:
        p=run(out,tag,[str(binary),kind,str(n),str(steps),str(out/tag)]);processes[tag]=p
        if p['exit_code']!=0 or p['stop_reason'] is not None:raise RuntimeError(f'process failed: {tag}')
    audit=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_periodic_flow_reference.py'),str(out),str(out/'audit.json')]);processes['audit']=audit
    report=json.loads((out/'audit.json').read_text()) if (out/'audit.json').exists() else None
    success=audit['exit_code']==0 and audit['stop_reason'] is None and report is not None and report['status']=='passed'
    files={str(p.relative_to(out)):sha(p) for p in out.rglob('*') if p.is_file()}
    record={'schema':'periodic-flow-run-v1','status':'passed' if success else 'failed','source_sha256':sources,'binary_sha256':sha(binary),'artifact_sha256':files,'processes':processes,'elapsed_seconds':time.monotonic()-start,'limitations':'Selected sources do not cover all dependencies; this is a synthetic periodic CPU experiment, not anatomy, wall, coupling, GPU or clinical validation.'}
    with (out/'run.json').open('x') as f:json.dump(record,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'status':record['status'],'elapsed_seconds':record['elapsed_seconds'],'audit':report},allow_nan=False),flush=True)
    return 0 if success else 1
if __name__=='__main__':raise SystemExit(main())
