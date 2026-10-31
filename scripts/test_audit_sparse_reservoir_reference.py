#!/usr/bin/env python3
"""Test rejection of corrupted compact reservoir reference campaign artifacts."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

AUDIT=Path(__file__).resolve().with_name('audit_sparse_reservoir_reference.py')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    if len(sys.argv)!=3:raise ValueError('usage: test_audit_sparse_reservoir_reference.py RUN_DIR NEW_OUTPUT')
    root,out=map(Path,sys.argv[1:]);cases={}
    for name in ('flow','volume','population','reference'):
        with tempfile.TemporaryDirectory(prefix='heart-reservoir-audit-') as tmp:
            d=Path(tmp)
            for file in ('run.json','reference.json'):shutil.copyfile(root/file,d/file)
            for case in ('n8-91','n16-363','n32-1450','n16-726','n16-1452'):shutil.copytree(root/case,d/case)
            if name in ('flow','volume'):
                p=d/'n8-91'/'report.json';data=json.loads(p.read_text())
                if name=='flow':data['records'][0]['port_nominal_m3_s'][0]+=1e-4
                else:data['records'][0]['volume_m3'][0]+=1e-5
                p.write_text(json.dumps(data))
            elif name=='population':
                p=d/'n8-91'/'final.f32';data=p.read_bytes();p.write_bytes(data[:-4])
            else:
                p=d/'reference.json';data=json.loads(p.read_text());data['cases'][0]['phases'][0]['pressure_difference_pa']+=1.;p.write_text(json.dumps(data))
            output=d/'audit.json';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
            proc=subprocess.run([sys.executable,str(AUDIT),str(d),str(output)],capture_output=True,env=env,check=False,timeout=120)
            cases[name]={'exit_code':proc.returncode,'output_created':output.exists(),'stderr_sha256':hashlib.sha256(proc.stderr).hexdigest()}
            if proc.returncode==0 or output.exists():raise RuntimeError('auditor accepted '+name)
    result={'schema':'sparse-reservoir-reference-guards-v1','status':'passed','audit_script_sha256':sha(AUDIT),'source_audit_sha256':sha(root/'audit.json'),'cases':cases}
    with out.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print('four corrupted campaign fixtures rejected')
if __name__=='__main__':main()
