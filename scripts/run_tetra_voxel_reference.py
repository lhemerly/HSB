#!/usr/bin/env python3
"""Run the bounded, nonclinical tetrahedral voxel mapping study."""
import hashlib,json,os,resource,shutil,signal,subprocess,time
from pathlib import Path
ROOT=Path('data/coronary-healthy-validation');SRC=ROOT/'prepared-v5';OUT=ROOT/'tetra-voxel-study-v2';PLAN=Path('docs/tetra-voxel-map-plan.md')
def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def size(path):return sum(x.stat().st_size for x in path.rglob('*') if x.is_file())
def limits():resource.setrlimit(resource.RLIMIT_AS,(6*1024**3,6*1024**3))
def main():
    OUT.mkdir(parents=True,exist_ok=False);start=time.monotonic();prep=json.loads((SRC/'preparation.json').read_text());input_path=SRC/'native-source.vtu';assert prep['case']=='0066_H_CORO_H' and sha(input_path)==prep['output_sha256']['native-source.vtu'] and not prep['physical_units_verified'] and not prep['timestamps_verified']
    sources=[Path(p) for p in ['Cargo.lock','crates/hemo-geom/src/voxel_map.rs','crates/hemo-geom/src/lib.rs','crates/hemo-geom/tests/voxel_map.rs','crates/hemo-coupling/tests/tetra_voxel_map.rs','crates/hemo-fields/examples/tetra_voxel_reference.rs','scripts/run_tetra_voxel_reference.py','docs/tetra-voxel-map-plan.md']];hashes={str(p):sha(p) for p in sources}
    for p in sources:
        dest=OUT/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    binary=OUT/'tetra_voxel_reference';shutil.copy2('target/release/examples/tetra_voxel_reference',binary)
    command=[str(binary),str(input_path),str(OUT/'data')]
    with (OUT/'stdout').open('x') as stdout,(OUT/'stderr').open('x') as stderr:
        p=subprocess.Popen(command,stdout=stdout,stderr=stderr,preexec_fn=limits,start_new_session=True)
        try:code=p.wait(timeout=180);timed_out=False
        except subprocess.TimeoutExpired:
            os.killpg(p.pid,signal.SIGKILL);p.wait();code=p.returncode;timed_out=True
    usage=resource.getrusage(resource.RUSAGE_CHILDREN);report_path=OUT/'data/report.json';native=json.loads(report_path.read_text()) if report_path.exists() else None
    artifacts={str(x.relative_to(OUT)):sha(x) for x in sorted((OUT/'data').rglob('*')) if x.is_file()} if (OUT/'data').exists() else {}
    assert all(sha(p)==h and sha(OUT/'sources'/p)==h for p,h in hashes.items())
    result={'schema':'tetra-voxel-reference-study-v1','case':'0066_H_CORO_H','source_vtu_sha256':sha(input_path),'source_preparation_sha256':sha(SRC/'preparation.json'),'source_sha256':hashes,'binary_sha256':sha(binary),'command':command,'exit_code':code,'timed_out':timed_out,'native_report':native,'artifact_sha256':artifacts,'wall_seconds':time.monotonic()-start,'child_max_rss_kib':usage.ru_maxrss,'cpu_user_seconds':usage.ru_utime,'cpu_system_seconds':usage.ru_stime,'output_bytes':size(OUT),'resource_limits':{'seconds':180,'address_space_bytes':6*1024**3,'candidate_tests_per_grid':50_000_000,'output_bytes':100*1024**2},'physical_units_verified':False,'timestamps_verified':False,'clinical_validation':False,'reserved_evaluation_loaded':False}
    result['resource_limits_met']=not timed_out and result['output_bytes']<=100*1024**2
    with (OUT/'study.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    with Path('docs/evidence/tetra-voxel-reference-study-v2.json').open('xb') as f:f.write((OUT/'study.json').read_bytes())
    print(json.dumps({'exit_code':code,'timed_out':timed_out,'resource_limits_met':result['resource_limits_met'],'runs':native['runs'] if native else [],'seconds':result['wall_seconds'],'peak_rss_kib':usage.ru_maxrss}),flush=True)
    return 0 if code==0 and result['resource_limits_met'] and native and all(r['status']=='completed' for r in native['runs']) else 2
if __name__=='__main__':raise SystemExit(main())
