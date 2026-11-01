#!/usr/bin/env python3
"""Real-case CLI admission and zero-exit-without-output failure controls."""
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def main():
    commands=json.loads((Path(sys.argv[1])/'commands.json').read_bytes())
    base=commands[0]['argv'];assert base[1]=='activation-slab'
    def replace(argv,key,value):
        result=argv.copy();result[result.index(key)+1]=str(value);return result
    controls=[]
    with tempfile.TemporaryDirectory(prefix='heart-activation-admission-') as tmp:
        root=Path(tmp)
        for key,value in [('--duration-ms','0'),('--duration-ms','21'),('--duration-ms','NaN'),('--model','unsupported'),('--ionic-step-ms','0'),('--ionic-step-ms','NaN'),('--ionic-step-ms','0.03')]:
            argv=base+([key,value] if key not in base else [])
            if key in base:argv=replace(base,key,value)
            out=root/f'invalid-{len(controls)}';argv=replace(argv,'--output',out)
            p=subprocess.run(argv,capture_output=True,text=True,timeout=10);assert p.returncode!=0 and not out.exists()
            controls.append({'case':key+'='+value,'rejected':True})
        out=root/'no-build';argv=replace(base,'--output',out);i=argv.index('--build-record');del argv[i:i+2]
        p=subprocess.run(argv,capture_output=True,text=True,timeout=10);assert p.returncode!=0 and not out.exists()
        controls.append({'case':'missing-build-record','rejected':True})
        out=root/'existing';out.mkdir();(out/'keep.txt').write_text('preserve')
        p=subprocess.run(replace(base,'--output',out),capture_output=True,text=True,timeout=10)
        assert p.returncode!=0 and list(out.iterdir())==[out/'keep.txt'] and (out/'keep.txt').read_text()=='preserve'
        controls.append({'case':'existing-destination','rejected':True})
        inputs=root/'inputs';shutil.copytree(base[base.index('--case-dir')+1],inputs)
        cfg=inputs/'electromechanics/slab/solver_Regazzoni.xml';cfg.write_bytes(cfg.read_bytes()+b'\n')
        out=root/'changed-input';argv=replace(replace(base,'--case-dir',inputs),'--output',out)
        p=subprocess.run(argv,capture_output=True,text=True,timeout=10);assert p.returncode!=0 and not out.exists()
        controls.append({'case':'changed-pinned-xml','rejected':True})
        # The source record is a local assertion, not authenticated provenance.
        # Even a rebound record and successful process must not fake output.
        fake=root/'empty-solver';fake.write_text('#!/bin/sh\nexit 0\n');fake.chmod(0o700)
        record=json.loads(Path(base[base.index('--build-record')+1]).read_bytes())
        record['solver_sha256']=hashlib.sha256(fake.read_bytes()).hexdigest()
        rebound=root/'build.json';rebound.write_text(json.dumps(record))
        out=root/'no-native-output';argv=replace(replace(replace(base,'--solver',fake),'--build-record',rebound),'--output',out)
        p=subprocess.run(argv,capture_output=True,text=True,timeout=10);assert p.returncode!=0
        receipt=json.loads((out/'execution.json').read_bytes());assert receipt['status']=='failed' and receipt['exit_code']==0 and not (out/'index.html').exists()
        controls.append({'case':'zero-native-exit-without-fields','rejected':True,'retained_failed_receipt':True})
    print(json.dumps({'schema':'heart-activation-cli-controls-v1','controls':controls,'passed':True,
                      'runner_sha256':hashlib.sha256(Path(base[0]).read_bytes()).hexdigest(),
                      'tester_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()}))


if __name__=='__main__':main()
