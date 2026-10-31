#!/usr/bin/env python3
"""Reconcile run, process and source hashes and repeat the independent audit."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    root=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir();rec=json.loads((root/'run.json').read_text())
    assert rec['schema']=='inertial-reservoir-run-v1' and rec['status']=='completed' and rec['source_integrity']
    for name,h in rec['source_sha256'].items():
        p=Path(name);assert not p.is_absolute() and '..' not in p.parts and sha(ROOT/p)==sha(root/'sources'/p)==h,name
    assert sha(root/'binary')==rec['binary_sha256']
    expected={'single-25','single-50','single-100','single-200','multi-50'};assert set(rec['processes'])==expected|{'audit'} and set(rec['case_sha256'])==expected
    for tag,row in rec['processes'].items():
        assert row==json.loads((root/f'{tag}.process.json').read_text()) and row['exit_code']==0 and row['stop_reason'] is None
        assert row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['output_bytes']<=256*1024*1024
        for stream in ('stdout','stderr'):assert sha(root/f'{tag}.{stream}')==row[f'{stream}_sha256']
    for tag,h in rec['case_sha256'].items():assert sha(root/tag/'case.json')==h
    assert sha(root/'audit.json')==rec['audit_sha256'] and json.loads((root/'audit.json').read_text())['status']=='passed'
    row=run(out,'audit-repeat',[sys.executable,str(ROOT/'scripts/audit_inertial_reservoir.py'),str(root),str(out/'audit.json')]);assert row['exit_code']==0 and row['stop_reason'] is None and sha(out/'audit.json')==sha(root/'audit.json')
    audit=json.loads((root/'audit.json').read_text());result={'schema':'inertial-reservoir-verification-v1','status':'passed','run_sha256':sha(root/'run.json'),'cases':rec['case_sha256'],'audit_sha256':rec['audit_sha256'],'verifier_sha256':sha(Path(__file__)),'refinement_ratios':audit['refinement_ratios'],'limitations':'Selected sources are not full dependency closure; synthetic lumped-fluid and solid coupling, no 1D waves, resolved 3D fluid or clinical validation.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
