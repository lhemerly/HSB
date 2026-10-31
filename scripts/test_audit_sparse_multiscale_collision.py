#!/usr/bin/env python3
"""Ensure the independent ledger audit rejects selected corrupted inputs."""
import hashlib
import json
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

AUDIT=Path(__file__).resolve().with_name('audit_sparse_multiscale_collision.py')
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    if len(sys.argv)!=3:raise ValueError('usage: test_audit_sparse_multiscale_collision.py RUN_DIR NEW_OUTPUT')
    root,out=map(Path,sys.argv[1:]);cases={}
    for name in ('population','transfer','index','cap_status'):
        with tempfile.TemporaryDirectory(prefix='heart-collision-audit-') as tmp:
            d=Path(tmp);shutil.copytree(root/'legacy',d/'legacy');shutil.copytree(root/'corrected',d/'corrected')
            if name=='population':
                p=d/'legacy'/'step-1.f32';raw=bytearray(p.read_bytes());v=struct.unpack_from('<f',raw,19*4+4)[0];struct.pack_into('<f',raw,19*4+4,v+0.001);p.write_bytes(raw)
            elif name=='index':
                p=d/'legacy'/'indices.u32';raw=bytearray(p.read_bytes());struct.pack_into('<I',raw,0,179);p.write_bytes(raw)
            else:
                p=d/'legacy'/'summary.json';item=json.loads(p.read_text())
                if name=='transfer':item['steps'][0]['port_mass_kg'][0]['outward_mass_kg']+=1e-9
                else:item['capped']={'status':'passed'}
                p.write_text(json.dumps(item))
            output=d/'audit.json';run=subprocess.run([sys.executable,str(AUDIT),str(d),str(output)],capture_output=True,check=False)
            cases[name]={'exit_code':run.returncode,'output_created':output.exists(),'stderr_sha256':hashlib.sha256(run.stderr).hexdigest()}
            if run.returncode==0 or output.exists():raise RuntimeError('auditor accepted '+name)
    result={'schema':'sparse-multiscale-collision-guards-v1','status':'passed','audit_script_sha256':sha(AUDIT),'source_audit_sha256':sha(root/'audit.json'),'cases':cases}
    with out.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print('four corruption guards rejected')
if __name__=='__main__':main()
