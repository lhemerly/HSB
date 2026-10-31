#!/usr/bin/env python3
"""Reconcile a saved follow-up and repeat its independent audit."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    root=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir();rec=json.loads((root/'run.json').read_text())
    assert rec['schema']=='inertial-network-wavefront-fine-run-v1' and rec['status']=='completed' and rec['source_integrity']
    for name,h in rec['source_sha256'].items():
        p=Path(name);assert not p.is_absolute() and '..' not in p.parts and sha(ROOT/p)==sha(root/'sources'/p)==h,name
    assert sha(root/'binary')==rec['binary_sha256']
    for name,h in rec['inputs'].items():assert sha(root/name)==h
    prior=json.loads((root/'previous-run.json').read_text());assert prior['status']=='completed' and prior['scientific_status']=='failed'
    assert prior['comparison_sha256']==sha(root/'previous-comparison.json') and prior['case_sha256']['case-128']==sha(root/'previous-128.json')
    assert prior['reference_sha256']==sha(root/'reference.json') and prior['reference_audit_sha256']==sha(root/'reference-audit.json')
    expected={'control-128','fine-128','fine-256','fine-512'};assert set(rec['case_sha256'])==expected and set(rec['processes'])==expected|{'audit'}
    for tag,row in rec['processes'].items():
        assert row==json.loads((root/f'{tag}.process.json').read_text()) and row['exit_code']==0 and row['stop_reason'] is None
        assert row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['output_bytes']<=256*1024*1024
        for stream in ('stdout','stderr'):assert sha(root/f'{tag}.{stream}')==row[f'{stream}_sha256']
    for tag,h in rec['case_sha256'].items():assert sha(root/tag/'case.json')==h
    assert sha(root/'audit.json')==rec['audit_sha256']
    audit=json.loads((root/'audit.json').read_text());assert audit['audit_integrity']=='passed' and audit['scientific_status']==rec['scientific_status']
    row=run(out,'audit-repeat',[sys.executable,str(ROOT/'scripts/audit_inertial_network_wavefront_fine.py'),str(root),str(out/'audit.json')]);assert row['exit_code']==0 and row['stop_reason'] is None and sha(out/'audit.json')==sha(root/'audit.json')
    result={'schema':'inertial-network-wavefront-fine-verification-v1','status':'passed','scientific_status':rec['scientific_status'],'run_sha256':sha(root/'run.json'),'cases':rec['case_sha256'],'audit_sha256':rec['audit_sha256'],'verifier_sha256':sha(Path(__file__)),'failed_scientific_checks':[k for k,v in audit['checks'].items() if not v],'limitations':'Selected sources are not full dependency closure; source-work and nonlinear vessel stages are not independently re-integrated. One synthetic fixture is not anatomical or clinical validation.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
