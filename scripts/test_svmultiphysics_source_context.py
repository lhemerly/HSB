#!/usr/bin/env python3
"""Opt-in checks against a completed pinned native run, preserving original files."""
import argparse
import json
from pathlib import Path
import shutil
import tempfile

from compare_svmultiphysics_upstream_run import native_build_context


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('run', type=Path)
    args = parser.parse_args()
    raw = (args.run / 'case/1-procs/result_005.vtu').read_bytes()
    good = native_build_context(args.run / 'execution.json', raw)
    assert good['source_revision'] == '100b5ac4ea54e501e7750efb669339c63963fc14'
    with tempfile.TemporaryDirectory() as tmp:
        work = Path(tmp) / 'run'
        shutil.copytree(args.run, work)
        for name, change in [
            ('build-record.json', lambda b: b.replace(b'"completed"', b'"failed"', 1)),
            ('execution.json', lambda b: b.replace(b'"solver_sha256"', b'"wrong_solver_sha256"', 1)),
            ('solver.log', lambda b: b + b'changed log\n'),
            ('case/solver.xml', lambda b: b + b' '),
        ]:
            path = work / name
            saved = path.read_bytes()
            changed = change(saved)
            assert changed != saved
            path.write_bytes(changed)
            try:
                native_build_context(work / 'execution.json', raw)
            except ValueError:
                pass
            else:
                raise AssertionError('changed identity accepted: ' + name)
            path.write_bytes(saved)
        try:
            native_build_context(work / 'execution.json', raw + b' ')
        except ValueError:
            pass
        else:
            raise AssertionError('different output bytes accepted')
    print(json.dumps({'status': 'passed', 'positive_build_run_binding': True,
                      'rejected_changes': ['build record', 'run solver identity', 'solver log',
                                           'retained input', 'output bytes'],
                      'scope': 'artifact binding only; no additional physics validation'}))


if __name__ == '__main__':
    main()
