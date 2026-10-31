#!/usr/bin/env python3
"""Reconcile sparse run, dense controls and independent residual audit."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    root=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir();rec=json.loads((root/'run.json').read_text());assert rec['schema']=='tetra-oseen-sparse-run-v1' and rec['status']=='completed' and rec['source_integrity']
    for name,h in rec['source_sha256'].items():
        p=Path(name);assert not p.is_absolute() and '..' not in p.parts and sha(ROOT/p)==sha(root/'sources'/p)==h,name
    assert sha(root/'binary')==rec['binary_sha256']
    for name,h in rec['inputs'].items():assert sha(root/'baseline'/name)==h
    old=json.loads((root/'baseline/run.json').read_text());assert old['status']=='completed' and old['scientific_status']=='failed'
    for name,h in rec['inputs'].items():
        if name!='run.json':assert old['outputs'][name]==h
    for name,h in rec['outputs'].items():assert sha(root/name)==h
    assert set(rec['processes'])=={f'case-{n}' for n in (2,3,4,5,6)}|{'audit'}
    for tag,row in rec['processes'].items():
        assert row==json.loads((root/f'{tag}.process.json').read_text()) and row['exit_code']==0 and row['stop_reason'] is None and row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['output_bytes']<=256*1024*1024
        for stream in ('stdout','stderr'):assert sha(root/f'{tag}.{stream}')==row[f'{stream}_sha256']
    audit=json.loads((root/'audit.json').read_text());assert audit['audit_integrity']=='passed' and audit['scientific_status']==rec['scientific_status']
    row=run(out,'audit-repeat',[sys.executable,str(ROOT/'scripts/audit_tetra_oseen_sparse.py'),str(root),str(out/'audit.json'),str(root/'baseline')]);assert row['exit_code']==0 and row['stop_reason'] is None and sha(out/'audit.json')==sha(root/'audit.json')
    result={'schema':'tetra-oseen-sparse-verification-v1','status':'passed','scientific_status':rec['scientific_status'],'run_sha256':sha(root/'run.json'),'audit_sha256':rec['outputs']['audit.json'],'verifier_sha256':sha(Path(__file__)),'failed_scientific_checks':[k for k,v in audit['checks'].items() if not v],'limitations':'Selected sources are not complete dependency closure; reused synthetic Oseen fixture is not general Navier-Stokes or clinical validation.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
