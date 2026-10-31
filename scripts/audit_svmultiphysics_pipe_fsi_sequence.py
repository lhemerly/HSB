#!/usr/bin/env python3
"""Independently audit every step and state link in a completed pipe sequence."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import sys


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('sequence', type=Path)
    parser.add_argument('new_audit_directory', type=Path)
    args = parser.parse_args()
    manifest_path = args.sequence / 'manifest.json'
    manifest = json.loads(manifest_path.read_bytes())
    expected = [f'step-{index:03}.json' for index in range(1, 6)]
    if (manifest.get('schema') != 'heart-svmultiphysics-pipe-fsi-sequence-v1'
            or manifest.get('completed') is not True or manifest.get('steps') != expected
            or manifest.get('physical_units_verified') is not False
            or manifest.get('external_solver_comparison') is not False):
        raise ValueError('invalid or incomplete sequence manifest')
    fluid_mode = manifest.get('fluid_mode', 'stokes')
    if fluid_mode not in ('stokes', 'nonlinear'):
        raise ValueError('invalid sequence fluid mode')
    has_backflow = 'backflow_coefficient' in manifest or 'backflow_boundary_tag' in manifest
    if has_backflow and (fluid_mode != 'nonlinear' or manifest.get('backflow_coefficient') != 0.2
                         or manifest.get('backflow_boundary_tag') != 'start'):
        raise ValueError('invalid sequence backflow configuration')
    strict = 'absolute_displacement_tolerance_m' in manifest or 'relative_displacement_tolerance' in manifest
    if strict and (type(manifest.get('absolute_displacement_tolerance_m')) not in (int, float)
                   or type(manifest.get('relative_displacement_tolerance')) not in (int, float)
                   or manifest.get('absolute_displacement_tolerance_m') != 1e-9
                   or manifest.get('relative_displacement_tolerance') != 0.):
        raise ValueError('invalid sequence strict coupling configuration')
    continuity = 'weak_continuity_absolute' in manifest or 'weak_continuity_relative' in manifest
    if continuity and (not strict or type(manifest.get('weak_continuity_absolute')) not in (int, float)
                       or type(manifest.get('weak_continuity_relative')) not in (int, float)
                       or manifest.get('weak_continuity_absolute') != 1e-10
                       or manifest.get('weak_continuity_relative') != 1e-7):
        raise ValueError('invalid sequence continuity configuration')
    if strict and fluid_mode != 'stokes' and not (has_backflow and continuity):
        raise ValueError('unsupported strict nonlinear sequence configuration')
    args.new_audit_directory.mkdir(exist_ok=False)
    auditor = Path(__file__).with_name('audit_svmultiphysics_pipe_fsi_probe.py')
    previous = None
    reports = []
    for index, name in enumerate(expected, 1):
        trace = args.sequence / name
        audit = args.new_audit_directory / f'audit-{index:03}.json'
        command = [sys.executable, str(auditor), str(trace), str(audit)]
        if previous is not None:
            command += ['--previous', str(previous)]
        result = subprocess.run(command, capture_output=True, text=True, check=False, timeout=120)
        if result.returncode != 0:
            raise ValueError(f'step {index} audit failed: {result.stderr.strip()}')
        record = json.loads(audit.read_bytes())
        trace_hash = digest(trace)
        if record.get('checks_passed') is not True or record.get('trace_sha256') != trace_hash:
            raise ValueError('step audit result mismatch')
        if record.get('fluid_mode', 'stokes') != fluid_mode:
            raise ValueError('step and manifest fluid modes differ')
        if has_backflow != ('backflow_coefficient' in record):
            raise ValueError('step and manifest backflow modes differ')
        if has_backflow and (record['backflow_coefficient'] != 0.2 or record.get('backflow_boundary_tag') != 'start'):
            raise ValueError('step and manifest backflow configuration differs')
        if strict != ('absolute_displacement_tolerance_m' in record):
            raise ValueError('step and manifest strict coupling modes differ')
        if strict and (record['absolute_displacement_tolerance_m'] != 1e-9
                       or record.get('relative_displacement_tolerance') != 0.):
            raise ValueError('step and manifest strict coupling configuration differs')
        if continuity != ('weak_continuity_absolute' in record):
            raise ValueError('step and manifest continuity modes differ')
        if continuity and (record['weak_continuity_absolute'] != 1e-10
                           or record.get('weak_continuity_relative') != 1e-7):
            raise ValueError('step and manifest continuity configuration differs')
        if previous is not None and record.get('previous_trace_sha256') != digest(previous):
            raise ValueError('previous trace digest mismatch')
        reports.append({'step':index, 'trace_sha256':trace_hash, 'audit_sha256':digest(audit)})
        previous = trace
    summary = {'schema':'heart-svmultiphysics-pipe-fsi-sequence-audit-v1',
               'checks_passed':True, 'manifest_sha256':digest(manifest_path), 'steps':reports,
               'limitations':'Solid and interface reassembly and recorded state continuity only; fluid PDE, physical units and upstream equivalence are not independently established.',
               'physical_units_verified':False, 'external_solver_comparison':False, 'clinical_validation':False}
    if fluid_mode == 'nonlinear':
        summary['fluid_mode'] = fluid_mode
    if has_backflow:
        summary['backflow_coefficient'] = 0.2
        summary['backflow_boundary_tag'] = 'start'
    if strict:
        summary['absolute_displacement_tolerance_m'] = 1e-9
        summary['relative_displacement_tolerance'] = 0.
    if continuity:
        summary['weak_continuity_absolute'] = 1e-10
        summary['weak_continuity_relative'] = 1e-7
    with (args.new_audit_directory / 'summary.json').open('x') as out:
        json.dump(summary, out, indent=2, sort_keys=True, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
