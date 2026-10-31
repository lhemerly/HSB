#!/usr/bin/env python3
"""Recheck the fixed synthetic comparison's recorded identities and limits."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    if len(sys.argv)!=4:raise ValueError('usage: verify_sparse_multiscale_collision.py RUN_DIR GUARDS_JSON NEW_OUTPUT')
    run_dir,guards_path,out=map(Path,sys.argv[1:]);run=json.loads((run_dir/'run.json').read_text());limits=run['limits']
    if run['schema']!='sparse-multiscale-collision-run-v1' or run['status']!='completed' or run['source_integrity']!='passed':raise ValueError('run status')
    if set(run['jobs'])!={'legacy','corrected','audit'}:raise ValueError('job inventory')
    for name,digest in run['source_sha256'].items():
        p=Path(name)
        if p.is_absolute() or '..' in p.parts or sha(ROOT/p)!=digest or sha(run_dir/'sources'/p)!=digest:raise ValueError('source hash '+name)
    if sha(run_dir/'binary')!=run['binary_sha256']:raise ValueError('binary hash')
    for name,job in run['jobs'].items():
        if job['exit_code']!=0 or job['stop_reason'] is not None or job['wall_seconds']>limits['wall_seconds'] or job['peak_rss_kib']>limits['rss_kib'] or job['output_bytes']>limits['output_bytes']:raise ValueError('process/resource '+name)
        for stream in ('stdout','stderr'):
            if sha(run_dir/(name+'.'+stream))!=job[stream+'_sha256']:raise ValueError('log '+name+' '+stream)
    audit_path=run_dir/'audit.json';audit=json.loads(audit_path.read_text())
    if sha(audit_path)!=run['audit_sha256'] or audit['schema']!='sparse-multiscale-collision-audit-v1' or audit['status']!='passed':raise ValueError('audit identity')
    for mode in ('legacy','corrected'):
        files=audit[mode]['input_sha256'];case=run_dir/mode
        if {p.name for p in case.iterdir() if p.is_file()}!=set(files):raise ValueError('artifact inventory '+mode)
        for name,digest in files.items():
            if Path(name).name!=name or sha(case/name)!=digest:raise ValueError('artifact hash '+mode+' '+name)
    guards=json.loads(guards_path.read_text())
    if guards['status']!='passed' or guards['audit_script_sha256']!=run['source_sha256']['scripts/audit_sparse_multiscale_collision.py'] or guards['source_audit_sha256']!=sha(audit_path) or len(guards['cases'])!=4 or any(v['exit_code']==0 or v['output_created'] for v in guards['cases'].values()):raise ValueError('audit guards')
    result={'schema':'sparse-multiscale-collision-verification-v1','status':'passed','run_sha256':sha(run_dir/'run.json'),'audit_sha256':sha(audit_path),'guards_sha256':sha(guards_path),'verifier_sha256':sha(Path(__file__)),
            'legacy':{'capped':audit['legacy']['capped'],'relative_absolute_collision':audit['legacy']['relative_absolute_collision']},
            'corrected':{'capped':audit['corrected']['capped'],'relative_absolute_collision':audit['corrected']['relative_absolute_collision']},
            'limitations':'Selected sources are not the complete dependency closure. Synthetic CPU bookkeeping; no independent 0D/1D integration, physical accuracy, GPU, coronary or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print('recorded sources, artifacts, logs, limits and corruption guards verified')
if __name__=='__main__':main()
