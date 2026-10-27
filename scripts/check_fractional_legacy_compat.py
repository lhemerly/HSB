#!/usr/bin/env python3
"""Replay fixed old alpha=1 CPU and Vulkan fixtures after metadata changes."""
import json,resource,shutil,subprocess,time
from pathlib import Path
from run_oblique_diagonal_channel import ROOT,sha
BASE=ROOT/'data/direct-flow-validation/oblique-diagonal-channel-v1'; AUDIT=ROOT/'data/direct-flow-validation/oblique-diagonal-channel-audit-v1/audit.json';OUT=ROOT/'data/direct-flow-validation/fractional-legacy-replay-v1'
def limits():
 resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3));resource.setrlimit(resource.RLIMIT_CPU,(180,181));resource.setrlimit(resource.RLIMIT_FSIZE,(100*1024**2,100*1024**2))
def main():
 OUT.mkdir();start=time.monotonic();old=json.loads((BASE/'run.json').read_text());audit=json.loads(AUDIT.read_text());assert audit['audit_integrity']=='passed' and audit['run_sha256']==sha(BASE/'run.json')
 names=['aligned-8-cpu','aligned-8-vulkan','oblique-8-cpu','oblique-8-vulkan'];binary=ROOT/'target/release/examples/oblique_diagonal_channel';shutil.copy2(binary,OUT/'fixture');sources=['crates/hemo-solver-3d/src/voxel/sparse/pressure.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/gpu.rs','crates/hemo-solver-3d/src/voxel/sparse/pressure/step.wgsl','crates/hemo-solver-3d/examples/oblique_diagonal_channel.rs','scripts/check_fractional_legacy_compat.py'];h={}
 for p in sources:
  dst=OUT/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/p,dst);h[p]=sha(dst)
 result={'baseline_run_sha256':sha(BASE/'run.json'),'baseline_audit_sha256':sha(AUDIT),'binary_sha256':sha(OUT/'fixture'),'source_sha256':h,'cases':{}}
 for name in names:
  orientation,n,backend=name.split('-');dest=OUT/name;begin=time.monotonic();p=subprocess.run([str(OUT/'fixture'),orientation,n,backend,str(dest)],capture_output=True,timeout=180,preexec_fn=limits);(OUT/(name+'.stdout')).write_bytes(p.stdout);(OUT/(name+'.stderr')).write_bytes(p.stderr);checks={}
  for file in ('original.u8','mask.u8','nodes.u32','indices.u32','sources.u32','initial.f32','one.f32','two.f32','final.f32'):
   expected=old['runs'][name]['outputs'][file];assert sha(BASE/name/file)==expected;checks[file]=p.returncode==0 and (dest/file).exists() and sha(dest/file)==expected
  row={'exit_code':p.returncode,'wall_seconds':time.monotonic()-begin,'files_equal':checks,'passed':p.returncode==0 and all(checks.values())};result['cases'][name]=row;print(name,row['passed'],flush=True)
 result['status']='passed' if all(x['passed'] for x in result['cases'].values()) else 'failed';result['wall_seconds']=time.monotonic()-start;(OUT/'result.json').write_text(json.dumps(result,indent=2)+'\n');return result['status']=='passed'
if __name__=='__main__':raise SystemExit(0 if main() else 2)
