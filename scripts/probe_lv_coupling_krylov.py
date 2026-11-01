#!/usr/bin/env python3
"""Bounded native-only linear-solver control; keep the coupled reference unchanged."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time

from audit_lv_coupling import compare, log_check


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('baseline_run', type=Path)
    p.add_argument('solver', type=Path)
    p.add_argument('new_output', type=Path)
    args = p.parse_args()
    baseline = args.baseline_run.resolve()
    record = json.loads((baseline/'execution.json').read_text())
    assert record['schema'] == 'heart-svmultiphysics-lv-coupled-v1' and record['status'] == 'completed_unvalidated'
    solver = args.solver.resolve()
    assert sha(solver) == record['solver_sha256']
    library = baseline/'case/libsvzero_interface.so'
    assert sha(library) == record['zero_d_library']['sha256']
    root = args.new_output.resolve()
    root.mkdir()
    plan = {'schema': 'heart-lv-coupled-krylov-control-v1', 'baseline_receipt_sha256': sha(baseline/'execution.json'),
            'solver_sha256': sha(solver), 'library_sha256': sha(library), 'krylov_dimensions': [100, 200],
            'allowed_changes': ['shared-library location', 'Krylov_space_dimension'],
            'acceptance': 'original eight reference gates/time/positive Jacobian and final nonlinear residuals; no linear warnings',
            'scope': 'fixed three-step native solver configuration control, not general physical validation'}
    (root/'plan.json').write_text(json.dumps(plan, indent=2)+'\n')
    environment = {k: os.environ[k] for k in ['HOME', 'USER'] if k in os.environ}
    environment.update(PATH='/usr/bin:/bin', LC_ALL='C', OMP_NUM_THREADS='1', OPENBLAS_NUM_THREADS='1',
        OPAL_PREFIX=record['runtime_prefix_asserted'], PMIX_PREFIX=record['runtime_prefix_asserted'],
        PRTE_PREFIX=record['runtime_prefix_asserted'], LD_LIBRARY_PATH=':'.join(record['library_directories_asserted']))
    reports = []
    for dimension in plan['krylov_dimensions']:
        out = root/f'krylov-{dimension}'
        out.mkdir()
        shutil.copytree(baseline/'original-case', out/'original-case')
        shutil.copytree(baseline/'original-case', out/'case')
        shutil.copyfile(library, out/'case/libsvzero_interface.so')
        original = (out/'case/solver.xml').read_bytes()
        old_library = b'../../../../svZeroDSolver/build/src/interface/libsvzero_interface.dylib'
        old_dimension = b'<Krylov_space_dimension> 50 </Krylov_space_dimension>'
        assert original.count(old_library) == original.count(old_dimension) == 1
        effective = original.replace(old_library, b'./libsvzero_interface.so').replace(old_dimension,
            f'<Krylov_space_dimension> {dimension} </Krylov_space_dimension>'.encode())
        (out/'case/solver.xml').write_bytes(effective)
        command = ['prlimit', '--cpu=90', '--as=8589934592', '--fsize=134217728', '--nofile=256', '--core=0', '--', str(solver), 'solver.xml']
        report = {'krylov_dimension': dimension, 'status': 'failed', 'solver_xml_sha256': sha(out/'case/solver.xml')}
        start = time.monotonic()
        try:
            with (out/'solver.log').open('x') as log:
                process = subprocess.run(command, cwd=out/'case', env=environment, stdout=log, stderr=subprocess.STDOUT, timeout=120)
            report.update(exit_code=process.returncode, elapsed_s=time.monotonic()-start)
            assert process.returncode == 0
            assert (out/'case/solver.xml').read_bytes() == effective
            report['reference'] = compare((out/'original-case/result_003.vtu').read_bytes(), (out/'case/1-procs/result_003.vtu').read_bytes())
            report['nonlinear_steps'] = log_check((out/'solver.log').read_bytes())
            report['status'] = 'passed' if report['reference']['passed'] and report['nonlinear_steps']['initial_iteration_linear_warnings'] == 0 else 'failed'
        except (AssertionError, OSError, ValueError, subprocess.TimeoutExpired) as exc:
            report['error'] = str(exc)
            report['elapsed_s'] = time.monotonic()-start
        report['solver_log_sha256'] = sha(out/'solver.log')
        (out/'result.json').write_text(json.dumps(report, indent=2, sort_keys=True, allow_nan=False)+'\n')
        reports.append(report)
        print(json.dumps({'krylov': dimension, 'status': report['status'], 'elapsed_s': report['elapsed_s'],
                          'warnings': report.get('nonlinear_steps', {}).get('initial_iteration_linear_warnings')}), flush=True)
    (root/'study.json').write_text(json.dumps({'plan': plan, 'results': reports}, indent=2, sort_keys=True)+'\n')


if __name__ == '__main__':
    main()
