#!/usr/bin/env python3
"""Recheck source, artifact and resource identities for the scale run."""
import hashlib
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b''): h.update(block)
    return h.hexdigest()


def main():
    if len(sys.argv) != 3: raise ValueError('usage: verify_selected_cut_scale <run-directory> <new-output-file>')
    run_dir, output = map(Path,sys.argv[1:]); run = json.loads((run_dir/'run.json').read_text())
    if run['schema'] != 'selected-cut-scale-run-v1' or run['clinical_validation'] or run.get('source_integrity') != 'passed':
        raise ValueError('run integrity or schema')
    if set(run['cases']) != {'8','16','24'}: raise ValueError('case inventory')
    for name,digest in run['source_sha256'].items():
        path = Path(name)
        if path.is_absolute() or '..' in path.parts or sha(ROOT/path) != digest or sha(run_dir/'sources'/path) != digest:
            raise ValueError('source hash: '+name)
    if sha(run_dir/'selected_cut_scale') != run['binary_sha256']: raise ValueError('binary hash')
    limits=run['limits']; results={}
    for n,row in run['cases'].items():
        if row['status'] != 'passed': raise ValueError('failed case '+n)
        for tag in (['native','audit','guards'] if n=='8' else ['native','audit']):
            p=row[tag]
            if p['exit_code'] != 0 or p['stop_reason'] is not None or p['wall_seconds']>limits['wall_seconds'] or p['peak_rss_kib']>limits['rss_kib'] or p['case_bytes']>limits['case_bytes']:
                raise ValueError('resource or process failure '+n+' '+tag)
            for stream in ('stdout','stderr'):
                if sha(run_dir/f'n{n}-{tag}.{stream}') != p[stream+'_sha256']:
                    raise ValueError('process log hash '+n+' '+tag)
        case=run_dir/f'n{n}';audit=json.loads((case/'audit.json').read_text())
        if sha(case/'audit.json') != row['audit_sha256'] or audit['status']!='passed' or audit['n']!=int(n) or audit['audit_script_sha256']!=run['source_sha256']['scripts/audit_selected_cut_scale.py']:
            raise ValueError('audit identity '+n)
        expected=set(audit['input_sha256']) | {'audit.json'}
        if n=='8':expected.add('audit-guards.json')
        if {p.name for p in case.iterdir() if p.is_file()} != expected:
            raise ValueError('case file inventory '+n)
        for name,digest in audit['input_sha256'].items():
            if Path(name).name != name or sha(case/name)!=digest: raise ValueError('case file hash '+n+' '+name)
        if n=='8':
            guards=json.loads((case/'audit-guards.json').read_text())
            if sha(case/'audit-guards.json')!=row['guards_sha256'] or guards['auditor_sha256']!=run['source_sha256']['scripts/audit_selected_cut_scale.py'] or guards['source_summary_sha256']!=sha(case/'summary.json') or len(guards['cases'])!=6 or any(v['exit_code']==0 or v['output_created'] for v in guards['cases'].values()):
                raise ValueError('corruption guards')
        results[n]={'source_cells':audit['source_cells'],'output_cells':audit['output_cells'],
                    'selected_cells':audit['selected_cells'],'cap_pairs':audit['cap_pairs'],
                    'native_wall_seconds':row['native']['wall_seconds'],'native_peak_rss_kib':row['native']['peak_rss_kib'],
                    'audit_wall_seconds':row['audit']['wall_seconds'],'audit_peak_rss_kib':row['audit']['peak_rss_kib']}
    with output.open('x') as f:
        json.dump({'schema':'selected-cut-scale-verification-v1','status':'passed','clinical_validation':False,
                   'run_sha256':sha(run_dir/'run.json'),'verifier_sha256':sha(Path(__file__)),
                   'source_files':len(run['source_sha256']),'cases':results,
                   'limitations':'Synthetic U-mesh; selected source snapshots do not cover the complete dependency closure. No public coronary, GPU, physiological or clinical validation.'},f,indent=2,allow_nan=False);f.write('\n')
    print('source, artifact and resource checks passed')


if __name__ == '__main__': main()
