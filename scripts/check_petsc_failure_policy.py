#!/usr/bin/env python3
"""Force a one-iteration PETSc failure and verify native execution aborts."""
import argparse
import hashlib
import json
import os
from pathlib import Path
import shutil
import subprocess
import time


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('native_build', type=Path)
    parser.add_argument('completed_startup', type=Path)
    parser.add_argument('new_output', type=Path)
    args = parser.parse_args()
    source = args.completed_startup.resolve()
    execution = json.loads((source / 'execution.json').read_bytes())
    assert execution['status'] == 'completed_unvalidated' and execution['steps'] == 1
    assert execution['linear_backend'] == 'petsc-cpu'
    assert execution['petsc_options_profile'] == 'fsils-restart-cap-v2'
    build = json.loads((args.native_build / 'build.json').read_bytes())
    solver = (args.native_build / build['binary_relative_path']).resolve()
    assert sha(solver) == build['solver_sha256'] == execution['solver_sha256']
    os.umask(0o077)
    args.new_output.mkdir(mode=0o700)
    output = args.new_output.resolve()
    case = output / 'case'
    shutil.copytree(source / 'original-case', case)
    shutil.copyfile(source / 'case/solver.xml', case / 'solver.xml')
    options = (source / 'case/petsc-options.inp').read_text()
    assert '-on_error_abort\n' in options and options.count('-ksp_max_it 100000\n') == 1
    (case / 'petsc-options.inp').write_text(options.replace('-ksp_max_it 100000\n', '-ksp_max_it 1\n'))
    environment = {'PATH': '/usr/bin:/bin', 'LC_ALL': 'C', 'OMP_NUM_THREADS': '1',
                   'OPENBLAS_NUM_THREADS': '1', 'PETSC_OPTIONS': '-options_file petsc-options.inp',
                   'LD_LIBRARY_PATH': ':'.join(execution['library_directories_asserted'])}
    for key in ['OPAL_PREFIX', 'PMIX_PREFIX', 'PRTE_PREFIX']:
        environment[key] = execution['runtime_prefix_asserted']
    if 'HOME' in os.environ:
        environment['HOME'] = os.environ['HOME']
    command = ['prlimit', '--cpu=30', '--as=8589934592', '--fsize=134217728', '--core=0',
               '--', str(solver), 'solver.xml']
    start = time.monotonic()
    with (output / 'solver.log').open('x') as log:
        result = subprocess.run(command, cwd=case, env=environment, stdin=subprocess.DEVNULL,
                                stdout=log, stderr=subprocess.STDOUT, timeout=60)
    text = (output / 'solver.log').read_text()
    saved = list((case / '1-procs').glob('result_*.vtu'))
    passed = result.returncode != 0 and not saved and 'DIVERGED_ITS' in text
    record = {'schema': 'heart-petsc-abort-control-v1', 'passed': passed,
              'exit_code': result.returncode, 'elapsed_s': time.monotonic() - start,
              'saved_native_results': len(saved), 'forced_max_krylov_iterations': 1,
              'source_startup_execution_sha256': sha(source / 'execution.json'),
              'solver_sha256': sha(solver), 'checker_sha256': sha(Path(__file__)),
              'options_sha256': sha(case / 'petsc-options.inp'),
              'log_sha256': sha(output / 'solver.log'),
              'scope': 'Intentional one-iteration negative control; verifies fatal PETSc error policy before native output, not simulation accuracy.'}
    (output / 'verification.json').write_text(json.dumps(record, indent=2, sort_keys=True) + '\n')
    print(json.dumps(record, indent=2))
    if not passed:
        raise SystemExit(1)


if __name__ == '__main__':
    main()
