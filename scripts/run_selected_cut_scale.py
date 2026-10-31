#!/usr/bin/env python3
"""Run the fixed selected-cut scale cases under resource and provenance bounds."""
import hashlib
import json
import os
from pathlib import Path
import resource
import shutil
import signal
import subprocess
import sys
import time

ROOT = Path(__file__).resolve().parents[1]
SOURCES = [
    'Cargo.toml', 'Cargo.lock', 'crates/hemo-geom/Cargo.toml',
    'crates/hemo-geom/src/lib.rs', 'crates/hemo-geom/src/volume.rs',
    'crates/hemo-geom/src/tetra_plane_split.rs', 'crates/hemo-geom/src/tetra_conforming_cut.rs',
    'crates/hemo-fields/Cargo.toml', 'crates/hemo-fields/src/lib.rs',
    'crates/hemo-fields/src/cut_transfer.rs', 'crates/hemo-fields/examples/selected_cut_scale.rs',
    'scripts/audit_selected_cut_scale.py', 'scripts/test_audit_selected_cut_scale.py',
    'scripts/run_selected_cut_scale.py',
    'docs/selected-cut-scale-plan.md',
]
WALL_LIMIT = 180.
RSS_LIMIT_KIB = 3 * 1024 * 1024
CASE_LIMIT = 256 * 1024 * 1024
FREE_MIN = 2 * 1024**3


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b''): h.update(b)
    return h.hexdigest()


def limits():
    resource.setrlimit(resource.RLIMIT_CPU, (180, 181))
    resource.setrlimit(resource.RLIMIT_AS, (4 * 1024**3, 4 * 1024**3))
    resource.setrlimit(resource.RLIMIT_FSIZE, (CASE_LIMIT, CASE_LIMIT))


def run(command, out, case, tag, env):
    if shutil.disk_usage(out).free < FREE_MIN: raise RuntimeError('insufficient disk headroom')
    start = time.monotonic(); reason = None
    stdout = out / (tag + '.stdout'); stderr = out / (tag + '.stderr')
    prefix = tag.rsplit('-', 1)[0]
    def case_size():
        files = (p for p in case.rglob('*') if p.is_file()) if case.exists() else ()
        return sum(p.stat().st_size for p in files) + sum(p.stat().st_size for p in out.glob(prefix + '-*.std*') if p.is_file())
    with stdout.open('xb') as so, stderr.open('xb') as se:
        proc = subprocess.Popen(command, stdout=so, stderr=se, env=env, preexec_fn=limits, start_new_session=True)
        while True:
            pid, status, usage = os.wait4(proc.pid, os.WNOHANG)
            if pid: break
            try:
                for line in Path(f'/proc/{proc.pid}/status').read_text().splitlines():
                    if line.startswith('VmRSS:') and int(line.split()[1]) > RSS_LIMIT_KIB:
                        reason = 'rss_limit'
            except FileNotFoundError:
                pass
            if time.monotonic()-start > WALL_LIMIT: reason = 'wall_limit'
            if shutil.disk_usage(out).free < FREE_MIN: reason = 'disk_headroom'
            if case_size() > CASE_LIMIT:
                reason = 'case_size'
            if reason:
                try: os.killpg(proc.pid, signal.SIGKILL)
                except ProcessLookupError: pass
            time.sleep(.05)
    code = os.waitstatus_to_exitcode(status)
    size = case_size()
    if size > CASE_LIMIT and reason is None: reason = 'case_size'
    if usage.ru_maxrss > RSS_LIMIT_KIB and reason is None: reason = 'rss_limit'
    if time.monotonic() - start > WALL_LIMIT and reason is None: reason = 'wall_limit'
    if shutil.disk_usage(out).free < FREE_MIN and reason is None: reason = 'disk_headroom'
    return {'command': command, 'exit_code': code, 'stop_reason': reason,
            'wall_seconds': time.monotonic()-start, 'peak_rss_kib': usage.ru_maxrss,
            'cpu_user_seconds': usage.ru_utime, 'cpu_system_seconds': usage.ru_stime,
            'case_bytes': size, 'stdout_sha256': sha(stdout), 'stderr_sha256': sha(stderr)}


def save(out, record):
    temporary = out / 'run.json.tmp'
    temporary.write_text(json.dumps(record, indent=2, allow_nan=False)+'\n')
    temporary.replace(out / 'run.json')


def main():
    if len(sys.argv) != 2: raise ValueError('usage: run_selected_cut_scale.py <new-output-directory>')
    out = Path(sys.argv[1]).resolve(); out.mkdir()
    binary = ROOT/'target/release/examples/selected_cut_scale'
    if not binary.is_file(): raise ValueError('release example must be built first')
    source_hash = {}
    for name in SOURCES:
        src = ROOT/name; dst = out/'sources'/name; dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(src, dst); source_hash[name] = sha(dst)
    shutil.copyfile(binary,out/'selected_cut_scale')
    os.chmod(out/'selected_cut_scale',0o755)
    record = {'schema':'selected-cut-scale-run-v1','clinical_validation':False,
              'source_sha256':source_hash,'binary_sha256':sha(out/'selected_cut_scale'),
              'limits':{'wall_seconds':WALL_LIMIT,'rss_kib':RSS_LIMIT_KIB,'case_bytes':CASE_LIMIT,'free_bytes':FREE_MIN},
              'cases':{str(n):{'status':'not_run'} for n in (8,16,24)}}
    save(out,record)
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1')
    for n in (8,16,24):
        case = out/f'n{n}'; row = {'status':'running'}; record['cases'][str(n)] = row; save(out,record)
        row['native'] = run([str(out/'selected_cut_scale'),str(n),str(case)],out,case,f'n{n}-native',env)
        if row['native']['exit_code'] != 0 or row['native']['stop_reason']:
            row['status']='native_failed'; save(out,record); return 1
        row['audit'] = run([sys.executable,str(ROOT/'scripts/audit_selected_cut_scale.py'),str(case),str(case/'audit.json')],out,case,f'n{n}-audit',env)
        if row['audit']['exit_code'] != 0 or row['audit']['stop_reason']:
            row['status']='audit_failed'; save(out,record); return 1
        audit = json.loads((case/'audit.json').read_text())
        if audit['status'] != 'passed' or audit['n'] != n:
            row['status']='audit_failed'; save(out,record); return 1
        if n == 8:
            row['guards'] = run([sys.executable,str(ROOT/'scripts/test_audit_selected_cut_scale.py'),str(case),str(case/'audit-guards.json')],out,case,f'n{n}-guards',env)
            if row['guards']['exit_code'] != 0 or row['guards']['stop_reason']:
                row['status']='guards_failed'; save(out,record); return 1
            row['guards_sha256'] = sha(case/'audit-guards.json')
        row['status']='passed'; row['audit_sha256']=sha(case/'audit.json'); save(out,record)
        print(f'n{n} passed: native {row["native"]["wall_seconds"]:.2f}s, audit {row["audit"]["wall_seconds"]:.2f}s',flush=True)
    if any(sha(ROOT/name)!=digest for name,digest in source_hash.items()):
        record['source_integrity']='failed';save(out,record);return 1
    record['source_integrity']='passed';save(out,record);return 0


if __name__ == '__main__': raise SystemExit(main())
