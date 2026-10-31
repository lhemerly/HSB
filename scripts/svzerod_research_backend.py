#!/usr/bin/env python3
"""Run a caller-supplied svZeroDSolver circuit as a bounded research backend.

This is a local research interface, not a clinical or multi-tenant service.
"""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import subprocess
import sys

MODULE_SHA256 = 'd95df5599ad50a3862a8b344524c006506b9eb5558d4f47814895cc305310eae'
MAX_INPUT_BYTES = 1_000_000
MAX_OUTPUT_BYTES = 128 * 1024 * 1024
MAX_SAMPLES = 30_000
MAX_FIELDS = 512
MAX_ROWS = 1_500_000
WALL_SECONDS = 120
CPU_SECONDS = 90
ADDRESS_SPACE_BYTES = 3 * 1024 * 1024 * 1024

# The child sets limits before importing native code. It is a resource-limited
# subprocess, not a security sandbox and does not make an untrusted case safe.
CHILD = r'''
import importlib.util, resource, sys
module_path, config_path, output_path = sys.argv[1:4]
cpu_seconds, address_space_bytes, file_bytes = map(int, sys.argv[4:7])
resource.setrlimit(resource.RLIMIT_CPU, (cpu_seconds, cpu_seconds+1))
resource.setrlimit(resource.RLIMIT_AS, (address_space_bytes, address_space_bytes))
resource.setrlimit(resource.RLIMIT_FSIZE, (file_bytes, file_bytes))
resource.setrlimit(resource.RLIMIT_NOFILE, (64, 64))
resource.setrlimit(resource.RLIMIT_CORE, (0, 0))
spec = importlib.util.spec_from_file_location('svzerod', module_path)
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)
sys.argv = ['svzerodsolver', config_path, output_path]
module.run_simulation_cli()
'''


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def unique_object(pairs):
    out = {}
    for key, value in pairs:
        if key in out:
            raise ValueError('duplicate JSON key')
        out[key] = value
    return out


def reject_constant(value):
    raise ValueError('nonfinite JSON number: '+value)


def validate_case(raw):
    if not 0 < len(raw) <= MAX_INPUT_BYTES:
        raise ValueError('case size limit')
    case = json.loads(raw, object_pairs_hook=unique_object, parse_constant=reject_constant)
    stack = [case]
    while stack:
        item = stack.pop()
        if isinstance(item, float) and not math.isfinite(item):
            raise ValueError('nonfinite case value')
        if isinstance(item, dict):
            stack.extend(item.values())
        elif isinstance(item, list):
            stack.extend(item)
    if not isinstance(case, dict) or not isinstance(case.get('simulation_parameters'), dict):
        raise ValueError('missing simulation parameters')
    settings = case['simulation_parameters']
    cycles = settings.get('number_of_cardiac_cycles')
    points = settings.get('number_of_time_pts_per_cardiac_cycle')
    if type(cycles) is not int or type(points) is not int or not 1 <= cycles <= 30 or not 2 <= points <= 10_001:
        raise ValueError('cycle or step limit')
    samples = cycles*(points-1)+1
    if samples > MAX_SAMPLES:
        raise ValueError('sample limit')
    interval = settings.get('output_interval', 1)
    if (settings.get('output_variable_based') is not True or settings.get('output_all_cycles') is not True
            or type(interval) is not int or interval != 1
            or settings.get('use_cycle_to_cycle_error', False) is not False
            or settings.get('coupled_simulation', False) is not False
            or settings.get('output_derivative', False) is not False):
        raise ValueError('requires variable-based full-cycle output at every step and fixed cycle count')
    return {'cycles': cycles, 'points_per_cycle': points, 'expected_samples': samples}


def validate_output(path, samples):
    if path.stat().st_size > MAX_OUTPUT_BYTES:
        raise ValueError('output size limit')
    csv.field_size_limit(4096)
    field_names = set(); reference_times = []; current = None; index = rows = 0
    with path.open(newline='') as stream:
        reader = csv.DictReader(stream)
        if reader.fieldnames != ['name', 'time', 'y']:
            raise ValueError('unexpected CSV header')
        for row in reader:
            rows += 1
            if rows > MAX_ROWS or None in row or any(v is None for v in row.values()):
                raise ValueError('malformed or oversized output')
            name = row['name']; t = float(row['time']); value = float(row['y'])
            if not name or len(name) > 256 or not math.isfinite(t) or not math.isfinite(value):
                raise ValueError('invalid output field or value')
            if name != current:
                if current is not None and index != samples:
                    raise ValueError('incomplete field')
                if name in field_names or len(field_names) >= MAX_FIELDS:
                    raise ValueError('duplicate or excessive fields')
                field_names.add(name); current = name; index = 0
            if index >= samples:
                raise ValueError('too many samples')
            if len(field_names) == 1:
                if index == 0 and t != 0.:
                    raise ValueError('initial time is not zero')
                if index and t <= reference_times[-1]:
                    raise ValueError('time grid is not strictly increasing')
                reference_times.append(t)
            elif index >= len(reference_times) or t != reference_times[index]:
                raise ValueError('field time grids differ')
            index += 1
    if not field_names or index != samples:
        raise ValueError('missing or incomplete output')
    return {'field_count':len(field_names), 'field_names':sorted(field_names),
            'samples_per_field':samples, 'rows':rows, 'first_time':reference_times[0],
            'last_time':reference_times[-1]}


def run(case_path, module_path, output_path, *, unit_declaration, provenance):
    if sys.platform != 'linux':
        raise ValueError('this resource-limited adapter requires Linux')
    if unit_declaration not in ('SI', 'unverified'):
        raise ValueError('units must be SI or unverified')
    if not isinstance(provenance, str) or not provenance.strip() or len(provenance) > 256:
        raise ValueError('a short caller-provided provenance label is required')
    case_path = Path(case_path); module_path = Path(module_path).resolve()
    if case_path.stat().st_size > MAX_INPUT_BYTES:
        raise ValueError('case size limit')
    raw = case_path.read_bytes(); bounds = validate_case(raw)
    if module_path.stat().st_size > 64*1024*1024 or digest(module_path.read_bytes()) != MODULE_SHA256:
        raise ValueError('unsupported external module hash')
    output = Path(output_path).resolve(); output.mkdir()
    case_file = output/'case.json'; csv_file = output/'output.csv'
    case_file.write_bytes(raw)
    result = {'schema':'heart-svzerod-research-backend-v1', 'status':'failed',
              'scope':'local research execution; no clinical or patient validation',
              'input_sha256':digest(raw), 'module_sha256':MODULE_SHA256,
              'adapter_sha256':digest(Path(__file__).read_bytes()),
              'caller_declared_units':unit_declaration, 'caller_provenance':provenance,
              'bounds':bounds, 'python_version':sys.version.split()[0],
              'limits':{'wall_seconds':WALL_SECONDS, 'cpu_seconds':CPU_SECONDS,
                        'address_space_bytes':ADDRESS_SPACE_BYTES, 'file_bytes':MAX_OUTPUT_BYTES}}
    try:
        env = {'PATH':os.defpath, 'OMP_NUM_THREADS':'1', 'OPENBLAS_NUM_THREADS':'1', 'MKL_NUM_THREADS':'1'}
        with (output/'solver.log').open('wb') as log:
            proc = subprocess.run([sys.executable, '-I', '-c', CHILD, str(module_path),
                                   str(case_file), str(csv_file), str(CPU_SECONDS),
                                   str(ADDRESS_SPACE_BYTES), str(MAX_OUTPUT_BYTES)], cwd=output, env=env,
                                  stdin=subprocess.DEVNULL, stdout=log, stderr=subprocess.STDOUT,
                                  timeout=WALL_SECONDS, check=False)
        result['exit_code'] = proc.returncode
        if proc.returncode != 0:
            raise RuntimeError('external solver failed; inspect solver.log')
        result['output'] = validate_output(csv_file, bounds['expected_samples'])
        result['output_sha256'] = digest(csv_file.read_bytes())
        result['status'] = 'passed'
    except (OSError, ValueError, RuntimeError, OverflowError, UnicodeError, csv.Error, subprocess.TimeoutExpired) as exc:
        result['error'] = str(exc)
    result['solver_log_sha256'] = digest((output/'solver.log').read_bytes()) if (output/'solver.log').exists() else None
    with (output/'execution.json').open('x') as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False); f.write('\n')
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case', type=Path); parser.add_argument('module', type=Path)
    parser.add_argument('new_output_directory', type=Path)
    parser.add_argument('--units', choices=('SI','unverified'), required=True)
    parser.add_argument('--provenance', required=True)
    args = parser.parse_args()
    result = run(args.case,args.module,args.new_output_directory,unit_declaration=args.units,provenance=args.provenance)
    print(json.dumps({'status':result['status'],'receipt':str(args.new_output_directory/'execution.json')}))
    if result['status'] != 'passed':
        raise SystemExit(1)


if __name__ == '__main__':
    main()
