#!/usr/bin/env python3
"""Exercise the separate-process envelope auditor on corrupted snapshots."""
import hashlib
import json
import shutil
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

AUDIT=Path(__file__).resolve().with_name('audit_sparse_multiscale_checkpoint.py')
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    if len(sys.argv)!=3:raise ValueError('usage: test_audit_sparse_multiscale_checkpoint.py RUN_DIR NEW_OUTPUT')
    root,out=map(Path,sys.argv[1:]);cases={}
    for name in ('version','population','network_clock','ledger'):
        with tempfile.TemporaryDirectory(prefix='heart-checkpoint-audit-') as tmp:
            d=Path(tmp)
            for mode in ('legacy','corrected'):
                shutil.copyfile(root/(mode+'.checkpoint'),d/(mode+'.checkpoint'))
                for suffix in ('writer','reader'):shutil.copytree(root/(mode+'-'+suffix),d/(mode+'-'+suffix))
            p=d/'legacy.checkpoint';data=bytearray(p.read_bytes())
            if name=='version':struct.pack_into('<I',data,8,2)
            elif name=='population':struct.pack_into('<f',data,96,float('nan'))
            elif name=='network_clock':struct.pack_into('<d',data,96+8**3*19*4+2*8,123.)
            else:struct.pack_into('<d',data,80,float('nan'))
            data[-32:]=hashlib.sha256(data[:-32]).digest();p.write_bytes(data)
            output=d/'audit.json';proc=subprocess.run([sys.executable,str(AUDIT),str(d),str(output)],capture_output=True,check=False,timeout=120)
            cases[name]={'exit_code':proc.returncode,'output_created':output.exists(),'stderr_sha256':hashlib.sha256(proc.stderr).hexdigest()}
            if proc.returncode==0 or output.exists():raise RuntimeError('auditor accepted '+name)
    result={'schema':'sparse-multiscale-checkpoint-guards-v1','status':'passed','audit_script_sha256':sha(AUDIT),'source_audit_sha256':sha(root/'audit.json'),'cases':cases}
    with out.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print('four rehashed invalid envelopes rejected')
if __name__=='__main__':main()
