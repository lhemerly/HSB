#!/usr/bin/env python3
"""Record CPU and actual Vulkan tests for the reusable voxel adapter."""
import argparse,hashlib,json,shutil,subprocess,time
from pathlib import Path


def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main(out):
    out.mkdir(parents=True,exist_ok=False);script=Path(__file__).resolve().relative_to(Path.cwd().resolve())
    paths=[script,Path('docs/voxel-flow-adapter-plan.md'),Path('Cargo.toml'),Path('Cargo.lock')]
    paths += [p for p in Path('crates/hemo-solver-3d').rglob('*') if p.is_file()]
    hashes={str(p):sha(p) for p in sorted(paths)}
    for p in paths:
        dst=out/'sources'/p;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dst)
    commands=[]
    for version in ['1.99.0','1.88.0']:
        commands.extend([
          (f'fmt-{version}',['cargo','+'+version,'fmt','--all','--','--check']),
          (f'cpu-test-{version}',['cargo','+'+version,'test','-p','hemo-solver-3d','--no-default-features','--locked','--offline']),
          (f'gpu-test-{version}',['cargo','+'+version,'test','-p','hemo-solver-3d','--features','gpu','--locked','--offline']),
          (f'hardware-test-{version}',['cargo','+'+version,'test','-p','hemo-solver-3d','--features','gpu','--locked','--offline','--','--ignored']),
          (f'cpu-clippy-{version}',['cargo','+'+version,'clippy','-p','hemo-solver-3d','--no-default-features','--all-targets','--locked','--offline','--','-D','warnings']),
          (f'gpu-clippy-{version}',['cargo','+'+version,'clippy','-p','hemo-solver-3d','--features','gpu','--all-targets','--locked','--offline','--','-D','warnings'])])
    commands += [('workspace-check',['cargo','+1.99.0','check','--workspace','--locked','--offline']),
      ('cpu-release',['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--no-default-features','--example','voxel_benchmark','--locked','--offline']),
      ('gpu-release',['cargo','+1.99.0','build','--release','-p','hemo-solver-3d','--features','gpu','--example','voxel_benchmark','--locked','--offline'])]
    rows=[];started=time.monotonic()
    for label,cmd in commands:
        begin=time.monotonic();p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=300)
        stdout=out/(label+'.stdout');stderr=out/(label+'.stderr');stdout.write_bytes(p.stdout);stderr.write_bytes(p.stderr)
        row={'name':label,'command':cmd,'exit_code':p.returncode,'wall_s':time.monotonic()-begin,'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr)};rows.append(row)
        print(json.dumps({'name':label,'exit_code':p.returncode,'wall_s':row['wall_s']}),flush=True)
        if p.returncode:break
        if label in ('cpu-release','gpu-release'):shutil.copy2('target/release/examples/voxel_benchmark',out/('voxel-benchmark-'+label))
    assert all(sha(p)==h for p,h in hashes.items())
    binaries={k:sha(out/('voxel-benchmark-'+k)) for k in ('cpu-release','gpu-release') if (out/('voxel-benchmark-'+k)).exists()}
    result={'schema':'hemo-voxel-build-checks-v1','passed':len(rows)==len(commands) and all(r['exit_code']==0 for r in rows),
      'source_sha256':hashes,'commands':rows,'binaries':binaries,'wall_s':time.monotonic()-started,'clinical_acceptance':False}
    with (out/'checks.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    return result['passed']

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);a=p.parse_args();raise SystemExit(0 if main(a.output) else 2)
