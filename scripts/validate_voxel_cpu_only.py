#!/usr/bin/env python3
"""Check the voxel CPU-only binary and explicit Vulkan rejection."""
import argparse,hashlib,json,shutil,subprocess
from pathlib import Path


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main(out,checks):
    out.mkdir(parents=True,exist_ok=False);build=json.loads(checks.read_text());assert build['passed']
    src=checks.parent/'voxel-benchmark-cpu-release';assert sha(src)==build['binaries']['cpu-release']
    binary=out/'voxel_benchmark';shutil.copy2(src,binary);seed=Path('data/direct-flow-validation/campaign-v2/nonuniform-8-1-cpu/initial.f32')
    tree=subprocess.run(['cargo','tree','-p','hemo-solver-3d','--no-default-features','--edges','normal','--locked','--offline'],capture_output=True,check=True)
    (out/'cargo-tree.txt').write_bytes(tree.stdout);assert b'wgpu' not in tree.stdout.lower() and b'burn' not in tree.stdout.lower()
    rows=[]
    for mode in ['cpu','vulkan']:
        target=out/mode;cmd=[str(binary),'irregular',str(seed),'8','91',mode,str(target)]
        p=subprocess.run(cmd,capture_output=True,timeout=120);(out/(mode+'.stdout')).write_bytes(p.stdout);(out/(mode+'.stderr')).write_bytes(p.stderr)
        if mode=='cpu':
            assert p.returncode==0
            reference=Path('data/direct-flow-validation/voxel-adapter-v2/irregular-8-91-cpu')
            equal={f:sha(target/f)==sha(reference/f) for f in ['shifted.f32','trial.f64','density.f64','velocity.f64','mask.u8']};assert all(equal.values())
        else:
            assert p.returncode!=0 and 'Vulkan support was not enabled' in json.loads((target/'failure.json').read_text())['error']
            assert not any((target/f).exists() for f in ['shifted.f32','trial.f64','density.f64','velocity.f64','mask.u8','report.json']);equal={}
        rows.append({'mode':mode,'command':cmd,'exit_code':p.returncode,'bitwise_equal':equal,'stdout_sha256':sha(out/(mode+'.stdout')),'stderr_sha256':sha(out/(mode+'.stderr'))})
    result={'schema':'hemo-voxel-cpu-only-check-v1','passed':True,'build_checks_sha256':sha(checks),'binary_sha256':sha(binary),
      'script_sha256':sha(__file__),'cargo_tree_sha256':sha(out/'cargo-tree.txt'),'no_gpu_or_burn_dependencies':True,
      'gpu_request_explicitly_rejected':True,'cpu_output_bitwise_equal':True,'runs':rows,'clinical_acceptance':False}
    with (out/'checks.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps({'passed':True,'cpu_output_bitwise_equal':True,'gpu_request_explicitly_rejected':True}))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);p.add_argument('--build-checks',required=True,type=Path);a=p.parse_args();main(a.output,a.build_checks)
