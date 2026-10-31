#!/usr/bin/env python3
"""Controlled local wall-interpolation ablation on restored CPU fixtures."""
import argparse
import gzip
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import time

import numpy as np
from audit_fractional_angle_holdout import L, T, exact, geometric_reference
from audit_sparse_pressure_vulkan import field

ROOT = Path(__file__).resolve().parents[1]
SOURCE = ROOT / 'scripts/pressure_oblique_link_closure.py'
OLD = 'new=np.where(qf>=.5,reflected/(2*qf)+(2*qf-1)*before[inside[wall_rows],wall_q]/(2*qf),2*qf*reflected+(1-2*qf)*before[wall_other,O[wall_q]])'
NEW = 'new=reflected.copy()'
CASES = {'fractional-8-cpu': 'n8-1x-link', 'fractional-16-cpu': 'n16-1x-link',
         'fractional-16-2x-cpu': 'n16-2x-link', 'fractional-16-4x-cpu': 'n16-4x-link'}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def worker(source, fixture, output):
    # Keep __file__ at the original source so its pinned inventory lookup is
    # unchanged. The transformed source is saved separately by the parent.
    sys.argv = [str(SOURCE), str(fixture), 'link', str(output)]
    exec(compile(source.read_text(), str(SOURCE), 'exec'),
         {'__name__': '__main__', '__file__': str(SOURCE)})


def main():
    p = argparse.ArgumentParser()
    p.add_argument('--worker', nargs=3, metavar=('SOURCE', 'FIXTURE', 'OUTPUT'))
    p.add_argument('--fixtures', type=Path)
    p.add_argument('--localization-audit', type=Path)
    p.add_argument('--output', type=Path)
    a = p.parse_args()
    if a.worker:
        worker(*(Path(x) for x in a.worker))
        return
    if a.fixtures is None or a.localization_audit is None or a.output is None:
        p.error('--fixtures, --localization-audit and --output are required')
    audit = json.loads((ROOT / 'docs/evidence/pressure-oblique-link-closure-audit.json').read_text())
    archive = json.loads((ROOT / 'docs/evidence/pressure-oblique-link-closure-run.json').read_text())
    loc_audit = json.loads(a.localization_audit.read_text())
    if loc_audit['status'] != 'passed' or sha(SOURCE) != archive['source_sha256']['scripts/pressure_oblique_link_closure.py']:
        raise ValueError('missing localization audit or source mismatch')
    for name, expected in archive['source_sha256'].items():
        if sha(ROOT / name) != expected:
            raise ValueError('archived source mismatch: ' + name)
    original = SOURCE.read_text()
    if original.count(OLD) != 1:
        raise ValueError('wall expression is not unique')
    a.output.mkdir(exist_ok=False)
    baseline = a.output / 'baseline.py'; variant = a.output / 'halfway.py'
    baseline.write_text(original); variant.write_text(original.replace(OLD, NEW))
    record = {'schema': 'pressure-link-wall-ablation-v1', 'clinical_validation': False,
              'source_sha256': sha(SOURCE), 'variant_sha256': sha(variant),
              'plan_sha256': sha(ROOT / 'docs/pressure-link-wall-ablation-plan.md'),
              'runner_sha256': sha(Path(__file__)), 'localization_audit_sha256': sha(a.localization_audit),
              'runs': {}, 'sensitivity': {}}
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1', MKL_NUM_THREADS='1',
               PYTHONPATH=str(ROOT / 'scripts'))
    states = {}
    for name, key in CASES.items():
        fixture = a.fixtures / name
        old_record = ('fractional-pressure-angle-holdout-run.json' if name in
                      ('fractional-8-cpu', 'fractional-16-cpu') else 'fractional-angle-timestep-run.json')
        expected = json.loads((ROOT / 'docs/evidence' / old_record).read_text())['runs'][name]['outputs']
        for file, digest in expected.items():
            if file != 'report.json' and sha(fixture / file) != digest:
                raise ValueError('fixture mismatch: ' + name + '/' + file)
        for arm, source in (('baseline', baseline), ('halfway', variant)):
            output = a.output / (name + '-' + arm)
            command = [sys.executable, str(Path(__file__).resolve()), '--worker', str(source.resolve()),
                       str(fixture.resolve()), str(output.resolve())]
            start = time.monotonic()
            with (a.output / (name + '-' + arm + '.stdout')).open('x') as stdout, (a.output / (name + '-' + arm + '.stderr')).open('x') as stderr:
                try:
                    proc = subprocess.run(command, env=env, stdout=stdout, stderr=stderr, timeout=180)
                    code, timed_out = proc.returncode, False
                except subprocess.TimeoutExpired:
                    code, timed_out = None, True
            row = {'command': command, 'exit_code': code, 'timeout': timed_out,
                   'wall_seconds': time.monotonic() - start, 'fixture_report_sha256': sha(fixture / 'report.json')}
            record['runs'][name + '-' + arm] = row
            if code != 0 or timed_out:
                (a.output / 'run.json').write_text(json.dumps(record, indent=2) + '\n')
                raise RuntimeError('ablation process failed: ' + name + '-' + arm)
            report = json.loads((output / 'report.json').read_text())
            row['report_sha256'] = sha(output / 'report.json')
            row['metrics'] = report['reference_errors']
            row['completed'] = report['completed']
            row['stopped_reason'] = report['stopped_reason']
            row['mass_without_source_subtraction'] = report['mass_without_any_source_subtraction']
            row['peak_mach'] = report['peak_mach_including_terminal']
            if arm == 'baseline' and row['metrics'] != audit['results'][key]['metrics']:
                raise ValueError('baseline metrics differ from published audit')
            if report['completed']:
                with gzip.open(output / 'terminal.f64.gz', 'rb') as f:
                    populations = np.frombuffer(f.read(), dtype='<f8').reshape(-1, 19)
                r = json.loads((fixture / 'report.json').read_text())
                idx = np.fromfile(fixture / 'indices.u32', dtype='<u4')
                _, velocity = field(np.tile(populations, (4, 1)), r)
                orig, _, _, _, s, radial = geometric_reference(r)
                selected = orig[idx] & (s[idx] >= .25 * L) & (s[idx] <= .75 * L)
                norm = float(np.linalg.norm(exact(radial[idx][selected], T)))
                states[name, arm] = (velocity, selected, norm)
            (a.output / 'run.json').write_text(json.dumps(record, indent=2, allow_nan=False) + '\n')
            print(name, arm, 'completed', report['completed'], 'metrics', row['metrics'], flush=True)
    for arm in ('baseline', 'halfway'):
        keys = [('fractional-16-cpu', arm), ('fractional-16-2x-cpu', arm), ('fractional-16-4x-cpu', arm)]
        if all(k in states for k in keys):
            first, second, third = [states[k] for k in keys]
            if not (np.array_equal(first[1], second[1]) and np.array_equal(first[1], third[1])):
                raise ValueError('timestep selection differs')
            d12 = float(np.linalg.norm((first[0] - second[0])[first[1]]) / first[2])
            d24 = float(np.linalg.norm((second[0] - third[0])[first[1]]) / first[2])
            record['sensitivity'][arm] = {'velocity_1x_2x': d12, 'velocity_2x_4x': d24,
                                          'passed': d12 <= .02 and d24 <= .02 and d24 <= d12}
        else:
            record['sensitivity'][arm] = {'passed': False, 'missing_completed_case': True}
    (a.output / 'run.json').write_text(json.dumps(record, indent=2, allow_nan=False) + '\n')


if __name__ == '__main__':
    main()
