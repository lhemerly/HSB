#!/usr/bin/env python3
"""Compare the bounded Rust periodic pressure query to frozen Python outputs."""
import hashlib
import json
import os
from pathlib import Path
import resource
import subprocess
import time

import numpy as np
from audit_beltrami_flow import exact

ROOT=Path('data/direct-flow-validation/periodic-pressure-translation-v2')
REPORT=Path('docs/evidence/periodic-pressure-translation-parity-v2.json')
BIN=Path('target/release/examples/periodic_pressure_fixture')
BEL=Path('docs/evidence/beltrami-velocity-pressure.json')
BEL_AUDIT=Path('docs/evidence/beltrami-velocity-pressure-audit.json')
MIX=Path('docs/evidence/mixed-velocity-pressure.json')
MIX_AUDIT=Path('docs/evidence/mixed-velocity-pressure-audit.json')
BEL_DIR=Path('data/direct-flow-validation/beltrami-v3')
BEL_OUT=Path('data/direct-flow-validation/beltrami-velocity-pressure-v1')
MIX_DIR=Path('data/direct-flow-validation/mixed-lattice-v2')
MIX_OUT=Path('data/direct-flow-validation/mixed-velocity-pressure-v1')
SOURCES=['Cargo.lock','crates/hemo-solver-3d/Cargo.toml','crates/hemo-solver-3d/src/lib.rs',
    'crates/hemo-solver-3d/src/periodic_pressure.rs','crates/hemo-solver-3d/tests/periodic_pressure.rs',
    'crates/hemo-solver-3d/examples/periodic_pressure_fixture.rs','scripts/benchmark_periodic_pressure_translation.py',
    'docs/periodic-pressure-rust-plan.md']


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    start=time.monotonic();ROOT.mkdir(parents=True,exist_ok=True)
    run_dir=ROOT/('run-'+str(time.time_ns()));run_dir.mkdir()
    bel=json.loads(BEL.read_text());ba=json.loads(BEL_AUDIT.read_text())
    mixed=json.loads(MIX.read_text());ma=json.loads(MIX_AUDIT.read_text())
    if not (bel['passed'] and ba['passed'] and mixed['passed'] and ma['passed'] and
        ba['diagnostic_sha256']==sha(BEL) and ma['diagnostic_sha256']==sha(MIX) and
        bel['original_benchmark_still_failed'] and mixed['original_mixed_corrected_gate_failed'] and mixed['original_beltrami_gate_failed']):
        raise ValueError('prior diagnostic status or digest')
    if not BIN.is_file():raise ValueError('build fixture before running benchmark')
    cases=[]
    for row in bel['runs']:
        n=row['n'];name=row['name'];ref_u,ref_p,_=exact(n,.05)
        cases.append({'key':'bel-'+name,'n':n,'input':BEL_DIR/name/'velocity.f64',
            'input_sha':row['input_velocity_sha256'],'expected_p':BEL_OUT/(name+'-pressure.npy'),
            'expected_v':BEL_OUT/(name+'-velocity.npy'),'expected_p_sha':row['pressure_sha256'],
            'expected_v_sha':row['velocity_sha256'],'pressure_norm':float(np.linalg.norm(ref_p)),
            'velocity_norm':float(np.linalg.norm(ref_u))})
    for row in mixed['runs']:
        n=row['n'];key=row['key'];variant=row['variant'];backend=row['backend'];steps=row['steps']
        path=MIX_DIR/variant/f'mixed-{n}-{steps}-{backend}'/'velocity.f64'
        reference=mixed['reference_sample_sha256'][str(n)]
        rp=MIX_OUT/f'reference-{n}-pressure.npy';rv=MIX_OUT/f'reference-{n}-velocity.npy'
        if sha(rp)!=reference['pressure'] or sha(rv)!=reference['velocity']:raise ValueError('mixed reference sample digest')
        cases.append({'key':'mixed-'+key,'n':n,'input':path,'input_sha':row['input_velocity_sha256'],
            'expected_p':MIX_OUT/(key+'-pressure.npy'),'expected_v':MIX_OUT/(key+'-velocity.npy'),
            'expected_p_sha':row['pressure_sha256'],'expected_v_sha':row['velocity_sha256'],
            'pressure_norm':float(np.linalg.norm(np.load(rp,allow_pickle=False))),
            'velocity_norm':float(np.linalg.norm(np.load(rv,allow_pickle=False)))})
    records=[];issues=[]
    if len(cases)!=30:raise ValueError('case count')
    for case in cases:
        name=case['key'];n=case['n'];out=run_dir/name
        if sha(case['input'])!=case['input_sha'] or sha(case['expected_p'])!=case['expected_p_sha'] or sha(case['expected_v'])!=case['expected_v_sha']:
            raise ValueError('frozen input or expected field digest: '+name)
        cmd=[str(BIN),str(n),'0.004','1060',str(case['input']),str(out)]
        begin=time.monotonic()
        try:
            p=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False,timeout=60)
            timed_out=False;code=p.returncode;stdout=p.stdout;stderr=p.stderr
        except subprocess.TimeoutExpired as error:
            timed_out=True;code=None;stdout=error.stdout or b'';stderr=error.stderr or b''
        (run_dir/(name+'.stdout')).write_bytes(stdout);(run_dir/(name+'.stderr')).write_bytes(stderr)
        rec={'key':name,'n':n,'command':cmd,'exit_code':code,'timed_out':timed_out,'process_wall_s':time.monotonic()-begin,
             'input_sha256':case['input_sha'],'expected_pressure_sha256':case['expected_p_sha'],'expected_velocity_sha256':case['expected_v_sha']}
        if code!=0 or timed_out:
            rec['passed']=False;issues.append(name+' fixture failed');records.append(rec);continue
        meta=json.loads(stdout);pressure=np.fromfile(out/'pressure.f64',dtype='<f8').reshape(n,n,n)
        velocity=np.fromfile(out/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        expected_p=np.load(case['expected_p'],allow_pickle=False);expected_v=np.load(case['expected_v'],allow_pickle=False)
        p_error=float(np.linalg.norm(pressure-expected_p)/case['pressure_norm'])
        v_error=float(np.linalg.norm(velocity-expected_v)/case['velocity_norm'])
        checks={'pressure_parity':p_error<=1e-9,'velocity_parity':v_error<=1e-9,
            'poisson_residual':meta['relative_poisson_residual']<=1e-10,
            'divergence':meta['normalized_spectral_divergence']<=1e-10,
            'finite':np.isfinite(pressure).all() and np.isfinite(velocity).all(),
            'mean_pressure':abs(float(pressure.mean()))<=1e-10}
        checks['finite']=bool(checks['finite'])
        rec.update({'pressure_normalized_difference':p_error,'velocity_normalized_difference':v_error,
            'pressure_mean_pa':float(pressure.mean()),'metadata':meta,'pressure_sha256':sha(out/'pressure.f64'),
            'velocity_sha256':sha(out/'velocity.f64'),'checks':checks,'passed':all(checks.values())})
        if not rec['passed']:issues.append(name+' parity/formulation gate')
        records.append(rec)
    passed=len(records)==30 and not issues and all(r['passed'] for r in records)
    report={'schema':'hemo-periodic-pressure-rust-parity-v1','passed':passed,'issues':issues,
        'run_dir':str(run_dir),'binary_sha256':sha(BIN),'selected_source_sha256':{p:sha(p) for p in SOURCES},
        'beltrami_diagnostic_sha256':sha(BEL),'beltrami_audit_sha256':sha(BEL_AUDIT),
        'mixed_diagnostic_sha256':sha(MIX),'mixed_audit_sha256':sha(MIX_AUDIT),'runs':records,
        'wall_s':time.monotonic()-start,'child_max_rss_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
        'scope':'CPU f64 implementation parity against saved Python outputs; not independent solver or clinical accuracy',
        'original_beltrami_and_mixed_gates_remain_failed':True}
    REPORT.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'passed':passed,'issues':issues,'runs':len(records),'wall_s':report['wall_s'],
        'max_pressure_difference':max((x.get('pressure_normalized_difference',0) for x in records),default=0),
        'max_velocity_difference':max((x.get('velocity_normalized_difference',0) for x in records),default=0)},indent=2))
    return 0 if passed else 1


if __name__=='__main__':raise SystemExit(main())
