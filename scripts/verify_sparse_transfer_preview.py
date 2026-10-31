#!/usr/bin/env python3
"""Verify source, process, and exact replay evidence, then repeat the scalar audit."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    root=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir();record=json.loads((root/'run.json').read_text())
    assert record['schema']=='sparse-transfer-preview-run-v1' and record['status']=='completed' and record['source_integrity']
    for name,digest in record['source_sha256'].items():
        p=Path(name);assert not p.is_absolute() and '..' not in p.parts and sha(ROOT/p)==sha(root/'sources'/p)==digest,name
    assert sha(root/'binary')==record['binary_sha256']
    expected={f'{mode}-{i}' for mode in ('two','preview') for i in (1,2,3)}|{'audit'}
    assert set(record['processes'])==expected
    for tag,row in record['processes'].items():
        assert row==json.loads((root/f'{tag}.process.json').read_text()) and row['exit_code']==0 and row['stop_reason'] is None
        assert row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['output_bytes']<=256*1024*1024
        for stream in ('stdout','stderr'):assert sha(root/f'{tag}.{stream}')==row[f'{stream}_sha256']
    assert sha(root/'audit.json')==record['audit_sha256'];audit=json.loads((root/'audit.json').read_text());assert audit['status']=='passed'
    row=run(out,'audit-repeat',[sys.executable,str(ROOT/'scripts/audit_sparse_transfer_preview.py'),str(root),str(out/'audit.json')])
    assert row['exit_code']==0 and row['stop_reason'] is None and sha(out/'audit.json')==sha(root/'audit.json')
    result={'schema':'sparse-transfer-preview-verification-v1','status':'passed','run_sha256':sha(root/'run.json'),'audit_sha256':sha(root/'audit.json'),'verifier_sha256':sha(Path(__file__)),'final_checkpoint_sha256':audit['exact_final_checkpoint_sha256'],'history_sha256':audit['exact_history_sha256'],'median_seconds':audit['median_seconds'],'limitations':'Selected source snapshots are not a full dependency closure. Synthetic aligned CPU fixture; no anatomical, GPU or clinical validation.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
