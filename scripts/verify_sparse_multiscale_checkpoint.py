#!/usr/bin/env python3
"""Verify the separate-process compact checkpoint replay evidence."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
JOBS=('legacy-write','legacy-read','corrected-write','corrected-read','audit')
def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def main():
    if len(sys.argv)!=4:raise ValueError('usage: verify_sparse_multiscale_checkpoint.py RUN_DIR GUARDS NEW_OUTPUT')
    root,guards_path,out=map(Path,sys.argv[1:]);run=json.loads((root/'run.json').read_text());limits=run['limits']
    if run['schema']!='sparse-multiscale-checkpoint-run-v1' or run['status']!='completed' or run['source_integrity']!='passed' or set(run['jobs'])!=set(JOBS):raise ValueError('run status')
    for name,digest in run['source_sha256'].items():
        p=Path(name)
        if p.is_absolute() or '..' in p.parts or sha(ROOT/p)!=digest or sha(root/'sources'/p)!=digest:raise ValueError('source '+name)
    if sha(root/'binary')!=run['binary_sha256']:raise ValueError('binary hash')
    for tag,row in run['jobs'].items():
        if row['exit_code']!=0 or row['stop_reason'] is not None or row['wall_seconds']>limits['wall_seconds'] or row['peak_rss_kib']>limits['rss_kib'] or row['output_bytes']>limits['output_bytes'] or json.loads((root/(tag+'.process.json')).read_text())!=row:raise ValueError('process/resource '+tag)
        for stream in ('stdout','stderr'):
            if sha(root/(tag+'.'+stream))!=row[stream+'_sha256']:raise ValueError('log '+tag+' '+stream)
    audit_path=root/'audit.json';audit=json.loads(audit_path.read_text())
    if sha(audit_path)!=run['audit_sha256'] or audit['status']!='passed':raise ValueError('audit identity')
    for mode in ('legacy','corrected'):
        record=audit['cases'][mode]
        if not record['cross_process_exact'] or sha(root/(mode+'.checkpoint'))!=record['partial']['sha256'] or sha(root/(mode+'-writer')/'final.bin')!=record['final']['sha256'] or sha(root/(mode+'-reader')/'final.bin')!=record['final']['sha256']:raise ValueError('checkpoint artifact '+mode)
    guards=json.loads(guards_path.read_text())
    if guards['status']!='passed' or guards['audit_script_sha256']!=run['source_sha256']['scripts/audit_sparse_multiscale_checkpoint.py'] or guards['source_audit_sha256']!=sha(audit_path) or len(guards['cases'])!=4 or any(x['exit_code']==0 or x['output_created'] for x in guards['cases'].values()):raise ValueError('corruption guards')
    result={'schema':'sparse-multiscale-checkpoint-verification-v1','status':'passed','run_sha256':sha(root/'run.json'),'audit_sha256':sha(audit_path),'guards_sha256':sha(guards_path),'verifier_sha256':sha(Path(__file__)),
            'cases':{mode:{'partial_sha256':audit['cases'][mode]['partial']['sha256'],'final_sha256':audit['cases'][mode]['final']['sha256'],'cross_process_exact':True} for mode in ('legacy','corrected')},
            'limitations':'Selected sources are not full dependency closure; checksum does not authenticate state. Synthetic CPU checkpoint test only; no anatomical or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print('sources, process records, checkpoints and corruption guards verified')
if __name__=='__main__':main()
