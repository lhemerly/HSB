#!/usr/bin/env python3
"""Reject deliberately corrupted compact multiscale campaign artifacts."""
import hashlib
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

AUDIT=Path(__file__).resolve().with_name('audit_sparse_multiscale_reference.py')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    if len(sys.argv)!=3:raise ValueError('usage: test_audit_sparse_multiscale_reference.py RUN_DIR NEW_OUTPUT')
    root,out=map(Path,sys.argv[1:]);results={}
    for name in ('port','network_ledger','population','reference'):
        with tempfile.TemporaryDirectory(prefix='heart-multiscale-audit-') as tmp:
            d=Path(tmp)
            for file in ('run.json','reference.json','reference-check.json'):shutil.copyfile(root/file,d/file)
            for case in ('n12-123','n24-492','n24-984','n24-1968'):shutil.copytree(root/case,d/case)
            if name in ('port','network_ledger'):
                p=d/'n12-123'/'report.json';x=json.loads(p.read_text())
                if name=='port':x['records'][0]['ports'][0]['outward_flow_m3_s']+=1e-4
                else:x['records'][0]['network_external_volume_in_m3']+=1e-5
                p.write_text(json.dumps(x))
            elif name=='population':
                p=d/'n12-123'/'final.f32';x=p.read_bytes();p.write_bytes(x[:-4])
            else:
                p=d/'reference.json';x=json.loads(p.read_text());x['cases'][0]['samples'][0]['pressure_pa'][0]+=1.;p.write_text(json.dumps(x))
            target=d/'audit.json';env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
            proc=subprocess.run([sys.executable,str(AUDIT),str(d),str(target)],capture_output=True,env=env,check=False,timeout=120)
            results[name]={'exit_code':proc.returncode,'output_created':target.exists(),'stderr_sha256':hashlib.sha256(proc.stderr).hexdigest()}
            if proc.returncode==0 or target.exists():raise RuntimeError('auditor accepted '+name)
    result={'schema':'sparse-multiscale-reference-guards-v1','status':'passed','audit_script_sha256':sha(AUDIT),'source_audit_sha256':sha(root/'audit.json'),'cases':results}
    with out.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print('four corrupted campaign fixtures rejected')
if __name__=='__main__':main()
