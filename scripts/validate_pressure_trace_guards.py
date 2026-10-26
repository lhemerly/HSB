#!/usr/bin/env python3
"""Exercise bounded trace-file reads and output guards with disposable inputs."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import tempfile


def sha(p):
    with Path(p).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def run(out,binary):
    out.mkdir(parents=True,exist_ok=False)
    executable=out/'pressure_trace';shutil.copy2(binary,executable)
    rows=[]
    with tempfile.TemporaryDirectory(prefix='hemo-trace-guards-') as tmp:
        tmp=Path(tmp);oversized=tmp/'sparse.f32'
        with oversized.open('wb') as f:f.truncate(256*1024*1024)
        for name,source,steps in [('oversized',oversized,23),('wrong_grid_steps',tmp/'missing',91)]:
            target=out/name;cmd=[str(executable),str(source),'8',str(steps),str(target)]
            stdout,stderr=out/(name+'.stdout'),out/(name+'.stderr')
            with stdout.open('x') as o,stderr.open('x') as e:
                p=subprocess.Popen(cmd,stdout=o,stderr=e);_,status,usage=os.wait4(p.pid,0)
                code=os.waitstatus_to_exitcode(status);p.returncode=code
            assert code!=0 and usage.ru_maxrss<64*1024
            failure=json.loads((target/'failure.json').read_text())
            expected='initial population length' if name=='oversized' else 'unsupported trace configuration'
            assert failure['status']=='failed' and expected in failure['error']
            rows.append({'name':name,'exit_code':code,'maximum_rss_kib':usage.ru_maxrss,
                         'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr),
                         'failure_sha256':sha(target/'failure.json')})
        target=out/'existing';target.mkdir();sentinel=target/'sentinel';sentinel.write_text('unchanged')
        stdout,stderr=out/'existing.stdout',out/'existing.stderr'
        with stdout.open('x') as o,stderr.open('x') as e:
            r=subprocess.run([str(executable),str(tmp/'missing'),'8','23',str(target)],stdout=o,stderr=e)
        assert r.returncode!=0 and sentinel.read_text()=='unchanged' and len(list(target.iterdir()))==1
        rows.append({'name':'existing_output','exit_code':r.returncode,'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr)})
    result={'schema':'hemo-pressure-trace-guards-v1','passed':True,'checks':rows,
            'binary_sha256':sha(executable),'script_sha256':sha(__file__),
            'source_sha256':sha('crates/hemo-solver-3d/examples/pressure_trace.rs'),
            'oversized_sparse_file_bytes':256*1024*1024,'clinical_acceptance':False,'upload_or_publication':False}
    with (out/'guards.json').open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps({'passed':True,'checks':len(rows),'oversized_peak_rss_kib':rows[0]['maximum_rss_kib']}))


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--binary',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();run(args.output,args.binary)
