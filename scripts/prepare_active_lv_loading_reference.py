#!/usr/bin/env python3
"""Audit published LV loading with two established integrators; emit fixed tables.

Development tool only. Requires numpy and scipy==1.16.3. The supplied source
directory contains the three byte-verified original upstream Python files.
No native solver or downstream displacement curve enters this calculation.
"""
import argparse
import ast
import contextlib
import hashlib
import importlib.util
import io
import json
from pathlib import Path
from unittest.mock import patch

import numpy as np
import scipy
from scipy.integrate import solve_ivp

from build_svmultiphysics_pinned import ROOT

AUTHOR_REVISION = 'c7d2d1ba6d680627dc465598dbf6b0363a75d604'
SVMP_REVISION = '100b5ac4ea54e501e7750efb669339c63963fc14'
SOURCES = {
    'activation_model.py': '44e9cf412da0f0a07308be2769068589b3b2dbb7',
    'pressure_model.py': '3c6c0e953ad2262b0b902f2312ed755cb65dca63',
    'generate_pressure.svmp.py': '7d3c3a9840a332aa16c18f1da775b994761b3af7',
}
# Chosen for loading accuracy before corrected-load native displacement runs.
MAXIMUM_INTEGRATOR_DIFFERENCE_PA = 1e-4


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def module(path, name):
    spec = importlib.util.spec_from_file_location(name, path)
    value = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(value)
    return value


def prepare(source, original_case, output):
    assert scipy.__version__ == '1.16.3'
    for name, expected in SOURCES.items():
        raw = (source/name).read_bytes()
        assert len(raw) < 20_000
        assert hashlib.sha1(b'blob '+str(len(raw)).encode()+b'\0'+raw).hexdigest() == expected
    original_manifest = json.loads((ROOT/'docs/evidence/svmultiphysics-active-lv-reference.json').read_bytes())
    for name in ['LV_stress.dat', 'pressure.dat']:
        assert sha(original_case/name) == original_manifest['files'][name]['sha256']

    # Execute only original parameter assignments and named RHS functions;
    # upstream plotting and file-writing code are deliberately not run.
    tree = ast.parse((source/'generate_pressure.svmp.py').read_bytes())
    names = {'S_plus', 'S_minus', 'g_pre', 'f', 'f_pre', 'a', 'a_pre', 'b', 'dpdt', 'dtaudt'}
    selected = [n for n in tree.body if
                isinstance(n, ast.Assign) and n.lineno < 25 or
                isinstance(n, ast.FunctionDef) and n.name in names]
    namespace = {'np': np}
    exec(compile(ast.Module(body=selected, type_ignores=[]), '<pinned-svmp-RHS>', 'exec'), namespace)
    author_active = module(source/'activation_model.py', 'published_active')
    author_pressure = module(source/'pressure_model.py', 'published_pressure')
    times = np.linspace(0, 1, 1001)
    record = {'schema': 'heart-active-lv-loading-reference-v1',
              'scipy_version': scipy.__version__, 'numpy_version': np.__version__,
              'generator_sha256': sha(Path(__file__)),
              'author_repository': 'https://github.com/finsberg/cardiac_benchmark',
              'author_revision': AUTHOR_REVISION, 'native_revision': SVMP_REVISION,
              'sources': {name: {'git_blob': blob, 'sha256': sha(source/name)} for name, blob in SOURCES.items()},
              'maximum_integrator_difference_pa': MAXIMUM_INTEGRATOR_DIFFERENCE_PA,
              'output_grid_s': {'start': 0, 'end': 1, 'step': .001, 'count': 1001},
              'parameters': namespace['params'], 'loads': {},
              'scope': 'published prescribed loading equations only; no displacement fit, native mechanics, circulation, patient or medical acceptance'}
    results = {}
    for name, rhs, method in [('LV_stress.dat', namespace['dtaudt'], 'RK45'),
                              ('pressure.dat', namespace['dpdt'], 'DOP853')]:
        original = np.loadtxt(original_case/name, skiprows=1)
        assert np.array_equal(original[:, 0], times) or np.allclose(original[:, 0], times, rtol=0, atol=1e-15)
        loose = solve_ivp(rhs, (0, 1), [0.], t_eval=times, method=method)
        fine_options = dict(method='DOP853', max_step=.00025, rtol=1e-11, atol=1e-9)
        fine = solve_ivp(rhs, (0, 1), [0.], t_eval=times, **fine_options)
        check = solve_ivp(rhs, (0, 1), [0.], t_eval=times,
                          method='Radau', max_step=.0005, rtol=1e-10, atol=1e-8)
        assert loose.success and fine.success and check.success
        # Run the other team's original equations with controlled integration.
        def controlled(*args, **kwargs):
            kwargs.update(method='Radau', max_step=.0005, rtol=1e-10, atol=1e-8)
            result = solve_ivp(*args, **kwargs)
            assert result.success
            return result
        with patch('scipy.integrate.solve_ivp', controlled), contextlib.redirect_stdout(io.StringIO()):
            independent = (author_active.activation_function((0, 1), t_eval=times)
                           if name == 'LV_stress.dat' else
                           author_pressure.pressure_function((0, 1), author_pressure.default_parameters_benchmark1(), t_eval=times))
        error = float(np.max(np.abs(check.y[0]-fine.y[0])))
        author_error = float(np.max(np.abs(independent-fine.y[0])))
        assert error <= MAXIMUM_INTEGRATOR_DIFFERENCE_PA and author_error <= MAXIMUM_INTEGRATOR_DIFFERENCE_PA
        assert np.isfinite(fine.y).all() and np.min(fine.y) >= 0
        if name == 'LV_stress.dat':
            assert np.max(np.abs(loose.y[0]-original[:, 1])) <= 5.1e-7
            inactive = np.array([namespace['a'](t, namespace['params']) <= 0 for t in times]) & (times <= .16)
            assert np.all(fine.y[0, inactive] == 0)
        text = '1001 512\n' + ''.join(f'{t:.6f} {value:.12e}\n' for t, value in zip(times, fine.y[0]))
        results[name] = text.encode()
        record['loads'][name] = {
            'original_sha256': sha(original_case/name),
            'original_default_solver': method,
            'original_default_reproduction_max_error_pa': float(np.max(np.abs(loose.y[0]-original[:, 1]))),
            'original_vs_corrected_max_error_pa': float(np.max(np.abs(fine.y[0]-original[:, 1]))),
            'radau_vs_dop853_max_error_pa': error,
            'independent_author_vs_dop853_max_error_pa': author_error,
            'corrected_integrator': fine_options,
            'verification_integrator': {'method': 'Radau', 'max_step': .0005, 'rtol': 1e-10, 'atol': 1e-8},
            'size': len(results[name]), 'sha256': hashlib.sha256(results[name]).hexdigest(),
            'all_integrator_gates_passed': True,
            'time_s': times.tolist(), 'original_pa': original[:, 1].tolist(), 'corrected_pa': fine.y[0].tolist()}
    output.mkdir()
    for name, raw in results.items():
        (output/name).write_bytes(raw)
    (output/'reference.json').write_text(json.dumps(record, indent=2, sort_keys=True, allow_nan=False)+'\n')
    return record


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('source', type=Path)
    parser.add_argument('original_case', type=Path)
    parser.add_argument('new_output', type=Path)
    args = parser.parse_args()
    result = prepare(args.source, args.original_case, args.new_output)
    print(json.dumps({name: {k: v for k, v in row.items() if k.endswith('_pa') and not isinstance(v, list)}
                      for name, row in result['loads'].items()}, indent=2))
