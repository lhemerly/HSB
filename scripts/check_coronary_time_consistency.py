#!/usr/bin/env python3
"""Check source-time phase consistency without claiming physical units."""
import argparse
import hashlib
import io
import json
import re
from pathlib import Path
from zipfile import ZipFile

import numpy as np

PROJECT_SHA256 = 'd375d7bc3620a13cbc302c8fb579992856efa38b903442553415e505209ae0f2'
BASE = '0066_H_CORO_H/Simulations/0002_0001/'


def sha256(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def scalar(text, pattern, label):
    matches = re.findall(pattern, text, re.MULTILINE)
    if len(matches) != 1:
        raise ValueError(f'expected exactly one {label}')
    value = float(matches[0])
    if not np.isfinite(value) or value <= 0:
        raise ValueError(f'{label} must be finite and positive')
    return value


def compare(steps, flow, waveform, dt, period):
    steps, flow, waveform = np.asarray(steps), np.asarray(flow), np.asarray(waveform)
    if (steps.shape != (201,) or steps.dtype.kind not in 'iu'
            or np.any(steps < 0) or np.any(np.diff(steps) <= 0)
            or not np.all(np.diff(steps) == np.diff(steps)[0])):
        raise ValueError('expected 201 regular increasing integer source steps')
    if flow.shape != (201,) or not np.isfinite(flow).all():
        raise ValueError('invalid inlet flow')
    if (waveform.ndim != 2 or waveform.shape[1] != 2 or len(waveform) < 3
            or not np.isfinite(waveform).all() or not np.isfinite(dt)
            or not np.isfinite(period) or dt <= 0 or period <= 0):
        raise ValueError('invalid waveform or time parameters')
    t, q = waveform.T
    if (abs(t[0]) > 1e-12 or abs(t[-1]-period) > 1e-12
            or np.any(np.diff(t) <= 0) or not np.isclose(q[0], q[-1], atol=1e-9, rtol=0)):
        raise ValueError('waveform must span one complete periodic cycle')

    def error(scale, phase):
        expected = np.interp(np.remainder(steps.astype(np.float64)*dt*scale + phase*period, period), t, q)
        rms = float(np.sqrt(np.mean(expected**2)))
        if rms == 0 or not np.isfinite(rms):
            raise ValueError('zero or invalid sampled waveform RMS')
        return float(np.sqrt(np.mean((flow-expected)**2))/rms)

    baseline = error(1, 0)
    phase_control = error(1, .1)
    timestep_control = error(2, 0)
    return {'normalized_rmse': baseline, 'phase_shift_control_normalized_rmse': phase_control,
            'double_timestep_control_normalized_rmse': timestep_control,
            'consistent_with_hypothesis': baseline <= .01 and phase_control > .1 and timestep_control > .1}


def run(archive, prepared):
    archive, prepared = Path(archive), Path(prepared)
    project_hash = sha256(archive)
    if project_hash != PROJECT_SHA256:
        raise ValueError('project archive differs from the recorded acquisition')
    manifest_path = prepared/'preparation.json'
    manifest = json.loads(manifest_path.read_text())
    if manifest['case'] != '0066_H_CORO_H' or manifest['split'] != 'training_candidate':
        raise ValueError('unexpected case or split')
    names = ['solver.inp', '0002_0001.svpre', 'field-contract.json', 'conditions.npz']
    hashes = {name: sha256(prepared/name) for name in names}
    if any(hashes[name] != manifest['output_sha256'][name] for name in names):
        raise ValueError('prepared input differs from preparation manifest')
    with ZipFile(archive) as z:
        contents = {name: z.read(BASE+name) for name in
                    ['solver.inp', '0002_0001.svpre', 'inflow.flow', 'numstart.dat']}
    if any(contents[name] != (prepared/name).read_bytes() for name in names[:2]):
        raise ValueError('prepared solver configuration differs from project archive')
    if contents['numstart.dat'].decode().strip() != '0':
        raise ValueError('simulation is not configured to start from zero')
    dt = scalar(contents['solver.inp'].decode(), r'^Time Step Size:\s*([^\s]+)\s*$', 'time step')
    period = scalar(contents['0002_0001.svpre'].decode(), r'^bct_period\s+([^\s]+)\s*$', 'period')
    waveform = np.loadtxt(io.BytesIO(contents['inflow.flow']), dtype=np.float64)
    contract = json.loads((prepared/'field-contract.json').read_text())
    if contract['case'] != '0066_H_CORO_H' or contract['split'] != 'training_candidate':
        raise ValueError('unexpected field contract')
    with np.load(prepared/'conditions.npz', allow_pickle=False) as values:
        flow = values['inlet_outward_flow_source'].copy()
    steps = np.asarray(contract['source_steps'])
    results = compare(steps, flow, waveform, dt, period)
    return {'schema': 'hemo-coronary-source-time-consistency-v1', 'case': '0066_H_CORO_H',
            'project_archive_sha256': project_hash, 'prepared_manifest_sha256': sha256(manifest_path),
            'prepared_input_sha256': hashes,
            'source_member_sha256': {name: hashlib.sha256(data).hexdigest() for name, data in contents.items()},
            'script_sha256': sha256(__file__), 'source_timestep': dt, 'source_period': period,
            'first_source_step': int(steps[0]), 'last_source_step': int(steps[-1]),
            'source_step_stride': int(steps[1]-steps[0]), 'samples': len(steps),
            'results': results, 'physical_units_verified': False, 'timestamps_verified': False,
            'absolute_cycle_number_verified': False, 'scientific_acceptance': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--archive', type=Path, required=True)
    parser.add_argument('--prepared', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    report = run(args.archive, args.prepared)
    args.output.write_text(json.dumps(report, indent=2, allow_nan=False)+'\n')
    print(json.dumps(report['results'], indent=2))
    return 0 if report['results']['consistent_with_hypothesis'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
