#!/usr/bin/env python3
"""Verify fixed reference campaign artifacts, provenance and resource records."""
import hashlib
import json
import sys
from pathlib import Path

ROOT=Path(__file__).resolve().parents[1]
CASES=('n8-91','n16-363','n32-1450','n16-726','n16-1452')
def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()
def process_check(root,tag,row,limits):
    if row['exit_code']!=0 or row['stop_reason'] is not None or row['wall_seconds']>limits['wall_seconds'] or row['peak_rss_kib']>limits['rss_kib'] or row['output_bytes']>limits['output_bytes']:
        raise ValueError('process/resource '+tag)
    process=json.loads((root/(tag+'.process.json')).read_text())
    if process!=row:raise ValueError('process record '+tag)
    for stream in ('stdout','stderr'):
        if sha(root/(tag+'.'+stream))!=row[stream+'_sha256']:raise ValueError('log '+tag+' '+stream)
def main():
    if len(sys.argv)!=4:raise ValueError('usage: verify_sparse_reservoir_reference.py RUN_DIR GUARDS NEW_OUTPUT')
    root,guard_path,out=map(Path,sys.argv[1:]);run=json.loads((root/'run.json').read_text());limits=run['limits']
    if run['schema']!='sparse-reservoir-reference-run-v1' or run['status']!='completed' or run['source_integrity']!='passed':raise ValueError('run status')
    for name,digest in run['source_sha256'].items():
        p=Path(name)
        if p.is_absolute() or '..' in p.parts or sha(ROOT/p)!=digest or sha(root/'sources'/p)!=digest:raise ValueError('source hash '+name)
    if sha(root/'binary')!=run['binary_sha256'] or sha(root/'reference.json')!=run['reference_sha256'] or sha(root/'reference.process.json')!=run['reference_process_sha256']:raise ValueError('binary/reference identity')
    reference=json.loads((root/'reference.json').read_text());process_check(root,'reference',json.loads((root/'reference.process.json').read_text()),limits)
    if not reference['passed'] or reference['reference_script_sha256']!=run['source_sha256']['scripts/reference_sparse_reservoir.py'] or reference['rk4_script_sha256']!=run['source_sha256']['scripts/reference_pressure_reservoir.py']:raise ValueError('reference provenance')
    if set(run['jobs'])!=set(CASES):raise ValueError('case inventory')
    for tag in CASES:process_check(root,tag,run['jobs'][tag],limits)
    process_check(root,'audit',run['audit_process'],limits)
    audit_path=root/'audit.json';audit=json.loads(audit_path.read_text())
    if sha(audit_path)!=run['audit_sha256'] or not audit['audit_passed'] or audit['scientific_passed']!=run['scientific_passed'] or audit['reference_sha256']!=run['reference_sha256'] or set(audit['cases'])!=set(CASES) or audit['incomplete']:
        raise ValueError('audit identity')
    for tag in CASES:
        case=root/tag;item=audit['cases'][tag]
        if {p.name for p in case.iterdir() if p.is_file()}!={'initial.f32','final.f32','report.json'}:raise ValueError('case artifact inventory '+tag)
        for file,key in [('initial.f32','initial_sha256'),('final.f32','final_sha256'),('report.json','report_sha256')]:
            if sha(case/file)!=item[key]:raise ValueError('case artifact hash '+tag+' '+file)
    guards=json.loads(guard_path.read_text())
    if guards['status']!='passed' or guards['audit_script_sha256']!=run['source_sha256']['scripts/audit_sparse_reservoir_reference.py'] or guards['source_audit_sha256']!=sha(audit_path) or len(guards['cases'])!=4 or any(x['exit_code']==0 or x['output_created'] for x in guards['cases'].values()):raise ValueError('corruption guards')
    result={'schema':'sparse-reservoir-reference-verification-v1','status':'passed','scientific_passed':audit['scientific_passed'],'gates':audit['gates'],
            'run_sha256':sha(root/'run.json'),'audit_sha256':sha(audit_path),'guards_sha256':sha(guard_path),'verifier_sha256':sha(Path(__file__)),
            'cases':{tag:{'pressure_error':audit['cases'][tag]['pressure_error'],'flow_error':audit['cases'][tag]['flow_error'],'wall_seconds':run['jobs'][tag]['wall_seconds'],'peak_rss_kib':run['jobs'][tag]['peak_rss_kib']} for tag in CASES},
            'limitations':'Selected source snapshots do not cover the complete dependency closure. Previously observed synthetic aligned channel only; no 1D network, GPU, coronary or clinical validation.'}
    with out.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print('source, reference, cases, logs, resource limits and corruption guards verified')
if __name__=='__main__':main()
