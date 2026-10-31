#!/usr/bin/env python3
"""Per-process resource monitor for the frozen sparse reservoir experiment."""
import hashlib
import json
import os
import resource
import shutil
import signal
import subprocess
import sys
import time
from pathlib import Path

WALL=120.;RSS=2*1024*1024;OUTPUT=256*1024*1024;FREE=2*1024**3
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def child_limits():
    resource.setrlimit(resource.RLIMIT_CPU,(120,121))
    resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
    resource.setrlimit(resource.RLIMIT_FSIZE,(OUTPUT,OUTPUT))
def run(out,tag,command):
    if shutil.disk_usage(out).free<FREE:raise RuntimeError('insufficient disk headroom')
    stdout=out/(tag+'.stdout');stderr=out/(tag+'.stderr');start=time.monotonic();reason=None
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    def size():return sum(p.stat().st_size for p in out.rglob('*') if p.is_file() and 'sources' not in p.parts and p.name!='binary')
    with stdout.open('xb') as so,stderr.open('xb') as se:
        process=subprocess.Popen(command,stdout=so,stderr=se,env=env,preexec_fn=child_limits,start_new_session=True)
        while True:
            pid,status,usage=os.wait4(process.pid,os.WNOHANG)
            if pid:break
            try:
                for line in Path(f'/proc/{process.pid}/status').read_text().splitlines():
                    if line.startswith('VmRSS:') and int(line.split()[1])>RSS:reason='rss_limit'
            except FileNotFoundError:pass
            if time.monotonic()-start>WALL:reason='wall_limit'
            if size()>OUTPUT:reason='output_limit'
            if shutil.disk_usage(out).free<FREE:reason='disk_headroom'
            if reason:
                try:os.killpg(process.pid,signal.SIGKILL)
                except ProcessLookupError:pass
            time.sleep(.05)
    elapsed=time.monotonic()-start;output_size=size()
    if usage.ru_maxrss>RSS and reason is None:reason='rss_limit'
    if elapsed>WALL and reason is None:reason='wall_limit'
    if output_size>OUTPUT and reason is None:reason='output_limit'
    if shutil.disk_usage(out).free<FREE and reason is None:reason='disk_headroom'
    result={'command':command,'exit_code':os.waitstatus_to_exitcode(status),'stop_reason':reason,'wall_seconds':elapsed,'peak_rss_kib':usage.ru_maxrss,'output_bytes':output_size,'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr)}
    with (out/(tag+'.process.json')).open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    return result
def main():
    if len(sys.argv)<4:raise ValueError('usage: sparse_reservoir_limited.py OUTPUT_DIR TAG COMMAND [ARGS]')
    out=Path(sys.argv[1]).resolve();out.mkdir();result=run(out,sys.argv[2],sys.argv[3:]);print(json.dumps(result),flush=True)
    return int(result['exit_code']!=0 or result['stop_reason'] is not None)
if __name__=='__main__':raise SystemExit(main())
