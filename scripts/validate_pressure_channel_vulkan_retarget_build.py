#!/usr/bin/env python3
"""Source-bound multiscale, coupling and network validation."""
import argparse,json,shutil,time
from pathlib import Path
import benchmark_direct_flow as base
import validate_synthetic_shunt as common

def main(out):
 start=time.monotonic();out.mkdir(parents=True,exist_ok=False);paths=[Path(x) for x in ('Cargo.toml','Cargo.lock','HEART_VISION.md','HEART_SPEC_ADJUSTMENT.md','docs/pressure-channel-vulkan-retarget-plan.md','scripts/validate_pressure_channel_vulkan_retarget_build.py','scripts/benchmark_direct_flow.py','scripts/validate_synthetic_shunt.py')]
 for name in ('hemo-core','hemo-solver-0d','hemo-solver-1d','hemo-solver-3d','hemo-coupling'):paths.extend(p for p in (Path('crates')/name).rglob('*') if p.is_file())
 hashes={str(p):common.sha(p) for p in paths}
 for p in paths:
  dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
 card=base.card_counters();used=base.used_bytes(card) if card else None;total=int((card/'mem_info_vram_total').read_text()) if card else None
 if used is None or total is None or total-used<1024**3:raise RuntimeError('hardware Vulkan headroom')
 commands=[]
 for version in ('1.88.0','1.99.0'):
  commands.extend([(f'solver-{version}',['cargo','+'+version,'test','-p','hemo-solver-3d','--lib','--test','pressure_channel','--locked','--offline']),
   (f'solver-gpu-lib-{version}',['cargo','+'+version,'test','-p','hemo-solver-3d','--features','gpu','--lib','--locked','--offline','--','--include-ignored','--test-threads=1']),
   (f'solver-gpu-{version}',['cargo','+'+version,'test','-p','hemo-solver-3d','--features','gpu','--test','pressure_channel_gpu','--locked','--offline','--','--ignored','--test-threads=1']),
   (f'solver-clippy-{version}',['cargo','+'+version,'clippy','-p','hemo-solver-3d','--all-targets','--features','gpu','--locked','--offline','--','-D','warnings']),
   (f'network-{version}',['cargo','+'+version,'test','-p','hemo-solver-1d','--locked','--offline']),
   (f'network-clippy-{version}',['cargo','+'+version,'clippy','-p','hemo-solver-1d','--all-targets','--locked','--offline','--','-D','warnings']),
   (f'tests-{version}',['cargo','+'+version,'test','-p','hemo-coupling','--features','pressure-channel-gpu','--lib','--test','circulation','--test','pressure_channel_circulation','--test','pressure_channel_circulation_checkpoint','--test','pressure_reservoir','--test','pressure_reservoir_checkpoint','--locked','--offline']),
   (f'gpu-{version}',['cargo','+'+version,'test','-p','hemo-coupling','--features','pressure-channel-gpu','--test','pressure_reservoir_gpu','--locked','--offline','--','--ignored','--test-threads=1']),
   (f'multiscale-gpu-{version}',['cargo','+'+version,'test','-p','hemo-coupling','--features','pressure-channel-gpu','--test','pressure_channel_circulation_gpu','--locked','--offline','--','--ignored','--test-threads=1']),
   (f'clippy-{version}',['cargo','+'+version,'clippy','-p','hemo-coupling','--all-targets','--features','pressure-channel-gpu','--locked','--offline','--','-D','warnings'])])
 commands.extend([('workspace',['cargo','+1.99.0','check','--workspace','--locked','--offline']),('default-tree',['cargo','+1.99.0','tree','-p','hemo-coupling','--no-default-features','-e','normal','--locked','--offline']),
  ('format',['rustfmt','+1.99.0','--edition','2024','--check','crates/hemo-solver-1d/src/lib.rs','crates/hemo-solver-1d/src/network.rs','crates/hemo-solver-1d/src/network/checkpoint.rs','crates/hemo-coupling/src/pressure_reservoir/circulation/checkpoint.rs','crates/hemo-coupling/tests/pressure_channel_circulation_checkpoint.rs','crates/hemo-coupling/examples/pressure_channel_circulation_checkpoint.rs','crates/hemo-coupling/examples/pressure_channel_circulation_refinement.rs','crates/hemo-coupling/examples/pressure_channel_circulation_vessel_refinement.rs','crates/hemo-coupling/examples/pressure_channel_circulation_vessel_fine.rs','crates/hemo-coupling/examples/pressure_channel_circulation_vessel_trace.rs','crates/hemo-coupling/tests/circulation.rs','crates/hemo-coupling/src/pressure_reservoir.rs','crates/hemo-coupling/src/pressure_reservoir/circulation.rs','crates/hemo-coupling/tests/pressure_channel_circulation.rs','crates/hemo-coupling/examples/pressure_channel_circulation.rs','crates/hemo-coupling/examples/support/pressure_channel_circulation.rs','crates/hemo-coupling/src/pressure_reservoir/gpu.rs','crates/hemo-coupling/tests/pressure_channel_circulation_gpu.rs','crates/hemo-coupling/examples/pressure_channel_circulation_vulkan.rs','crates/hemo-coupling/examples/pressure_channel_circulation_exchange.rs','crates/hemo-coupling/examples/pressure_channel_circulation_f64.rs','crates/hemo-coupling/examples/pressure_channel_circulation_rounding.rs','crates/hemo-coupling/examples/pressure_channel_circulation_spatial.rs','crates/hemo-solver-3d/src/pressure_channel.rs','crates/hemo-solver-3d/src/pressure_channel/gpu.rs','crates/hemo-solver-3d/tests/pressure_channel.rs','crates/hemo-solver-3d/tests/pressure_channel_gpu.rs','crates/hemo-coupling/src/pressure_reservoir/gpu.rs','crates/hemo-coupling/tests/pressure_channel_circulation_gpu.rs','crates/hemo-coupling/tests/pressure_reservoir_gpu.rs','crates/hemo-coupling/examples/pressure_reservoir_gpu_fixture.rs'])])
 rows=[]
 for name,cmd in commands:
  row=common.execute(cmd,out/(name+'.stdout'),out/(name+'.stderr'),start+1800);row['name']=name;row['passed']=row['exit_code']==0 and row['resource_passed'];rows.append(row);print(json.dumps({'name':name,'passed':row['passed']}),flush=True)
 tree=(out/'default-tree.stdout').read_text();checks={'commands':all(x['passed'] for x in rows),'no_default_optional':all(x not in tree for x in ('hemo-solver-3d','wgpu','sha2')),
  'sources_unchanged':all(common.sha(p)==h for p,h in hashes.items()),'resources':time.monotonic()-start<=1800 and sum(p.stat().st_size for p in out.rglob('*') if p.is_file())<=1024**3}
 result={'schema':'pressure-channel-vulkan-retarget-build-v1','passed':all(checks.values()),'checks':checks,'commands':rows,'source_sha256':hashes,'initial_device_wide_vram_bytes':used,'total_vram_bytes':total,'wall_s':time.monotonic()-start,'clinical_acceptance':False}
 (out/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n');print(json.dumps({'passed':result['passed'],'checks':checks}),flush=True);return result['passed']
if __name__=='__main__':
 p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
