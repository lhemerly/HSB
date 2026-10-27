#!/usr/bin/env python3
"""Diagnose rejected holdout controls without altering solver acceptance."""
import json,resource,shutil,subprocess,time
from pathlib import Path
from run_fractional_angle_holdout import ROOT,sha
BASE=ROOT/'data/direct-flow-validation/fractional-angle-holdout-v1';AUDIT=ROOT/'data/direct-flow-validation/fractional-angle-holdout-audit-v1/audit.json';OUT=ROOT/'data/direct-flow-validation/fractional-angle-failed-control-probe-v1'
def limits():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();old=json.loads((BASE/'run.json').read_text());audit=json.loads(AUDIT.read_text());assert audit['status']=='failed' and audit['audit_integrity']=='passed' and audit['run_sha256']==sha(BASE/'run.json')
 paths=['crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/sparse.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/gpu.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/step.wgsl','crates/hemo-solver-3d/examples/fractional_angle_holdout.rs']
 for p in paths:assert sha(ROOT/p)==old['source_sha256'][p]==sha(BASE/'sources'/p)
 original=(ROOT/'crates/hemo-solver-3d/examples/fractional_angle_holdout.rs').read_text();probe=(ROOT/'crates/hemo-solver-3d/examples/fractional_angle_holdout_probe.rs').read_text();old_head='//! Fixed new-angle and lattice-phase holdout for fractional cap pressures.';new_head='//! Diagnostic-only reproduction of the rejected uniform holdout control.';trace='''    eprintln!(
        "trial_diagnostics {}",
        json!({"steps":diag.steps,"maximum_mach":diag.maximum_mach,"initial_interior_mass_kg":diag.initial_interior_mass_kg,"mass_balance_residual_kg":diag.mass_balance_residual_kg})
    );
''';assert probe.replace(new_head,old_head,1).replace(trace,'',1)==original
 src=paths+['crates/hemo-solver-3d/examples/fractional_angle_holdout_probe.rs','docs/fractional-angle-failed-control-probe-plan.md','scripts/run_fractional_angle_failed_control_probe.py'];hashes={}
 for p in src:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);hashes[p]=sha(dst)
 shutil.copy2(ROOT/'target/release/examples/fractional_angle_holdout_probe',OUT/'probe');result={'baseline_run_sha256':sha(BASE/'run.json'),'baseline_audit_sha256':sha(AUDIT),'binary_sha256':sha(OUT/'probe'),'source_sha256':hashes,'cases':{}}
 for backend in ('cpu','vulkan'):
  name=f'uniform-8-{backend}';dest=OUT/name;begin=time.monotonic();proc=subprocess.run([str(OUT/'probe'),'uniform','8',backend,str(dest)],capture_output=True,timeout=180,preexec_fn=limits);(OUT/(name+'.stdout')).write_bytes(proc.stdout);(OUT/(name+'.stderr')).write_bytes(proc.stderr);checks={}
  for p,h in old['runs'][name]['outputs'].items():checks[p]=sha(BASE/name/p)==h and sha(dest/p)==h
  diagnostics=[json.loads(line.split(' ',1)[1]) for line in proc.stderr.decode().splitlines() if line.startswith('trial_diagnostics ')];assert proc.returncode==old['runs'][name]['exit_code']==1 and checks and all(checks.values()) and diagnostics
  result['cases'][name]={'exit_code':proc.returncode,'wall_seconds':time.monotonic()-begin,'inputs_identical':checks,'trial_diagnostics':diagnostics,'stderr_sha256':sha(OUT/(name+'.stderr'))};print(json.dumps({'case':name,'trial_diagnostics':diagnostics}),flush=True)
 result['status']='diagnostics_recorded';result['wall_seconds']=time.monotonic()-start;(OUT/'result.json').write_text(json.dumps(result,indent=2)+'\n')
if __name__=='__main__':main()
