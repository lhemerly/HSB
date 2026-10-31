#!/usr/bin/env python3
"""Run the fixed synthetic collision comparison with resource and source bounds."""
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

ROOT=Path(__file__).resolve().parents[1]
SOURCES=['Cargo.toml','Cargo.lock','crates/hemo-coupling/Cargo.toml','crates/hemo-coupling/src/lib.rs',
         'crates/hemo-coupling/src/sparse_pressure_reservoir.rs','crates/hemo-coupling/src/sparse_pressure_reservoir/circulation.rs',
         'crates/hemo-coupling/examples/sparse_multiscale_collision.rs','crates/hemo-coupling/examples/support/pressure_channel_circulation.rs',
         'crates/hemo-solver-3d/src/lib.rs','crates/hemo-solver-3d/src/voxel.rs','crates/hemo-solver-3d/src/voxel/sparse.rs',
         'crates/hemo-solver-3d/src/voxel/sparse/pressure.rs','docs/sparse-multiscale-collision-comparison-plan.md',
         'scripts/audit_sparse_multiscale_collision.py','scripts/run_sparse_multiscale_collision.py']
RSS=2*1024*1024;WALL=120.;SIZE=32*1024*1024;FREE=1024**3
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def limits():
    resource.setrlimit(resource.RLIMIT_CPU,(120,121))
    resource.setrlimit(resource.RLIMIT_AS,(3*1024**3,3*1024**3))
    resource.setrlimit(resource.RLIMIT_FSIZE,(SIZE,SIZE))
def save(out, obj):
    p=out/'run.json.tmp';p.write_text(json.dumps(obj,indent=2,allow_nan=False)+'\n');p.replace(out/'run.json')
def run(out, name, command):
    if shutil.disk_usage(out).free<FREE:raise RuntimeError('disk headroom')
    stdout=out/(name+'.stdout');stderr=out/(name+'.stderr'); start=time.monotonic();reason=None
    def size():return sum(p.stat().st_size for p in out.rglob('*') if p.is_file() and 'sources' not in p.parts and p.name!='binary')
    with stdout.open('xb') as so,stderr.open('xb') as se:
        process=subprocess.Popen(command,stdout=so,stderr=se,preexec_fn=limits,start_new_session=True)
        while True:
            pid,status,usage=os.wait4(process.pid,os.WNOHANG)
            if pid:break
            try:
                for line in Path(f'/proc/{process.pid}/status').read_text().splitlines():
                    if line.startswith('VmRSS:') and int(line.split()[1])>RSS:reason='rss_limit'
            except FileNotFoundError:pass
            if time.monotonic()-start>WALL:reason='wall_limit'
            if size()>SIZE:reason='output_limit'
            if shutil.disk_usage(out).free<FREE:reason='disk_headroom'
            if reason:
                try:os.killpg(process.pid,signal.SIGKILL)
                except ProcessLookupError:pass
            time.sleep(.05)
    elapsed=time.monotonic()-start;output_size=size()
    if usage.ru_maxrss>RSS and reason is None:reason='rss_limit'
    if elapsed>WALL and reason is None:reason='wall_limit'
    if output_size>SIZE and reason is None:reason='output_limit'
    if shutil.disk_usage(out).free<FREE and reason is None:reason='disk_headroom'
    return {'command':command,'exit_code':os.waitstatus_to_exitcode(status),'stop_reason':reason,'wall_seconds':elapsed,'peak_rss_kib':usage.ru_maxrss,'output_bytes':output_size,'stdout_sha256':sha(stdout),'stderr_sha256':sha(stderr)}
def main():
    if len(sys.argv)!=2:raise ValueError('usage: run_sparse_multiscale_collision.py NEW_DIRECTORY')
    out=Path(sys.argv[1]).resolve();out.mkdir()
    binary=ROOT/'target/release/examples/sparse_multiscale_collision'
    sources={}
    for name in SOURCES:
        dst=out/'sources'/name;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(ROOT/name,dst);sources[name]=sha(dst)
    shutil.copyfile(binary,out/'binary');os.chmod(out/'binary',0o755)
    record={'schema':'sparse-multiscale-collision-run-v1','status':'running','source_sha256':sources,'binary_sha256':sha(out/'binary'),
            'limits':{'wall_seconds':WALL,'rss_kib':RSS,'output_bytes':SIZE,'free_bytes':FREE},'jobs':{}}
    save(out,record)
    for mode in ('legacy','corrected'):
        row=run(out,mode,[str(out/'binary'),mode,str(out/mode)]);record['jobs'][mode]=row;save(out,record)
        if row['exit_code']!=0 or row['stop_reason'] is not None:record['status']='failed';save(out,record);return 1
        print(mode+' run complete',flush=True)
    audit=run(out,'audit',[sys.executable,str(ROOT/'scripts/audit_sparse_multiscale_collision.py'),str(out),str(out/'audit.json')]);record['jobs']['audit']=audit
    if audit['exit_code']!=0 or audit['stop_reason'] is not None:record['status']='audit_failed';save(out,record);return 1
    record['audit_sha256']=sha(out/'audit.json')
    record['source_integrity']='passed' if all(sha(ROOT/name)==h for name,h in sources.items()) else 'failed'
    record['status']='completed' if record['source_integrity']=='passed' else 'source_changed';save(out,record)
    print('independent ledger audit complete',flush=True)
    return 0 if record['status']=='completed' else 1
if __name__=='__main__':raise SystemExit(main())
