#!/usr/bin/env python3
"""Verify the recorded N=44 synthetic challenge and its saved artifacts."""
import json
import math
import sys
from pathlib import Path

from verify_selected_cut_scale import ROOT, sha


def main():
    if len(sys.argv) != 4:
        raise ValueError('usage: verify_selected_cut_scale_large.py <run-dir> <guards-json> <new-output>')
    run_dir, guards_path, output = map(Path, sys.argv[1:])
    run = json.loads((run_dir / 'run.json').read_text())
    if run['schema'] != 'selected-cut-scale-large-v1' or run['clinical_validation'] or run.get('source_integrity') != 'passed':
        raise ValueError('run schema or source integrity')
    for name, digest in run['source_sha256'].items():
        path = Path(name)
        if path.is_absolute() or '..' in path.parts or sha(ROOT / path) != digest or sha(run_dir / 'sources' / path) != digest:
            raise ValueError('source hash: ' + name)
    if sha(run_dir / 'selected_cut_scale') != run['binary_sha256']:
        raise ValueError('binary hash')
    limits, row = run['limits'], run['case']
    if row['status'] != 'passed' or row['n'] != 44:
        raise ValueError('case status')
    for tag in ('native', 'audit'):
        p = row[tag]
        if p['exit_code'] != 0 or p['stop_reason'] is not None or p['wall_seconds'] > limits['wall_seconds'] or p['peak_rss_kib'] > limits['rss_kib'] or p['case_bytes'] > limits['case_bytes']:
            raise ValueError('resource or process failure: ' + tag)
        for stream in ('stdout', 'stderr'):
            if sha(run_dir / f'n44-{tag}.{stream}') != p[stream + '_sha256']:
                raise ValueError('log hash: ' + tag + ' ' + stream)
    case = run_dir / 'n44'
    audit = json.loads((case / 'audit.json').read_text())
    if sha(case / 'audit.json') != row['audit_sha256'] or audit['schema'] != 'selected-cut-scale-audit-v1' or audit['status'] != 'passed' or audit['clinical_validation'] or audit['n'] != 44 or audit['audit_script_sha256'] != run['source_sha256']['scripts/audit_selected_cut_scale.py']:
        raise ValueError('audit identity')
    if (audit['source_cells'], audit['selected_cells'], audit['cap_pairs']) != (3577728, 11616, 15488):
        raise ValueError('mesh counts')
    for name in ('max_vertex_error_m', 'max_parent_volume_relative_error', 'max_parent_p1_relative_error', 'max_boundary_area_relative_error', 'max_cap_pressure_difference_pa'):
        if not math.isfinite(audit[name]) or audit[name] > 1e-9:
            raise ValueError('audit error: ' + name)
    if {p.name for p in case.iterdir() if p.is_file()} != set(audit['input_sha256']) | {'audit.json'}:
        raise ValueError('case inventory')
    for name, digest in audit['input_sha256'].items():
        if Path(name).name != name or sha(case / name) != digest:
            raise ValueError('case file hash: ' + name)
    guards = json.loads(guards_path.read_text())
    if guards['auditor_sha256'] != run['source_sha256']['scripts/audit_selected_cut_scale.py'] or len(guards['cases']) != 6 or any(v['exit_code'] == 0 or v['output_created'] for v in guards['cases'].values()):
        raise ValueError('corruption guards')
    result = {'schema': 'selected-cut-scale-large-verification-v1', 'status': 'passed', 'clinical_validation': False,
              'run_sha256': sha(run_dir / 'run.json'), 'guards_sha256': sha(guards_path), 'verifier_sha256': sha(Path(__file__)),
              'source_files': len(run['source_sha256']), 'source_cells': audit['source_cells'], 'output_cells': audit['output_cells'],
              'selected_cells': audit['selected_cells'], 'cap_pairs': audit['cap_pairs'], 'native': row['native'], 'audit': row['audit'],
              'limitations': 'Synthetic U-mesh; source snapshots do not cover the complete dependency closure. No coronary, GPU, physiological or clinical validation.'}
    with output.open('x') as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write('\n')
    print('large synthetic run, artifacts, resource bounds, and corruption guards verified')


if __name__ == '__main__':
    main()
