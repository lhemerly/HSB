#!/usr/bin/env python3
"""Bind Taylor-Green benchmark binaries and sources to cross-toolchain checks."""
import argparse,hashlib,json
from pathlib import Path


def sha(p):
    with open(p,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main(out,checks):
    root=Path('data/direct-flow-validation/voxel-taylor-v1');result=json.loads((root/'results.json').read_text());contract=json.loads((root/'contract.json').read_text());build=json.loads(checks.read_text())
    assert result['completed'] and all(result['variant_passed'].values()) and build['passed'] and len(build['commands'])==15
    assert sha(root/'contract.json')==result['contract_sha256'] and build['binaries']['gpu-release']==contract['binary_sha256']['voxel']
    assert sha(root/'voxel-executable')==contract['binary_sha256']['voxel']
    assert sha(root/'seed-executable')==contract['binary_sha256']['seed']==sha('target/release/examples/taylor_seed')
    for p,h in result['source_sha256'].items():assert sha(root/'sources'/p)==h and sha(p)==h,p
    for p,h in build['source_sha256'].items():assert sha(checks.parent/'sources'/p)==h and sha(p)==h,p
    for row in build['commands']:
        assert row['exit_code']==0 and sha(checks.parent/(row['name']+'.stdout'))==row['stdout_sha256'] and sha(checks.parent/(row['name']+'.stderr'))==row['stderr_sha256']
    f64=Path('data/direct-flow-validation/centered-tube-v1');reference=json.loads((f64/'contract.json').read_text())
    assert sha(f64/'contract.json')==contract['f64_source_contract_sha256'] and sha(f64/'f64-executable')==contract['binary_sha256']['f64']==reference['binary_sha256']['f64']
    for p,h in reference['source_sha256'].items():assert sha(f64/'sources'/p)==h,p
    audit=Path('data/direct-flow-validation/voxel-taylor-audit-v1.json');assert json.loads(audit.read_text())['passed'] and json.loads(audit.read_text())['results_sha256']==sha(root/'results.json')
    record={'schema':'hemo-voxel-taylor-build-binding-v1','passed':True,'script_sha256':sha(__file__),'results_sha256':sha(root/'results.json'),
      'contract_sha256':sha(root/'contract.json'),'build_checks_sha256':sha(checks),'audit_sha256':sha(audit),
      'voxel_binary_sha256':contract['binary_sha256']['voxel'],'seed_binary_sha256':contract['binary_sha256']['seed'],
      'f64_binary_sha256':contract['binary_sha256']['f64'],'source_files':len(result['source_sha256']),
      'build_commands':len(build['commands']),'clinical_acceptance':False}
    with out.open('x') as f:json.dump(record,f,indent=2);f.write('\n')
    print(json.dumps(record))

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',required=True,type=Path);p.add_argument('--build-checks',required=True,type=Path);a=p.parse_args();main(a.output,a.build_checks)
