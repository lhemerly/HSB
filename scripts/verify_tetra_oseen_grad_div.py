#!/usr/bin/env python3
"""Reconcile source, controls and processes, and repeat quadrature audit."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    root=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir();rec=json.loads((root/'run.json').read_text());assert rec['schema']=='tetra-oseen-grad-div-run-v1' and rec['status']=='completed' and rec['source_integrity']
    for name,h in rec['source_sha256'].items():
        p=Path(name);assert not p.is_absolute() and '..' not in p.parts and sha(ROOT/p)==sha(root/'sources'/p)==h,name
    for group in ('binaries','inputs','outputs'):
        for name,h in rec[group].items():assert sha(root/name)==h
    old=json.loads((root/'previous-run.json').read_text());mini=json.loads((root/'previous-mini-run.json').read_text());assert old['scientific_status']=='failed' and old['case_sha256']['case-2']==sha(root/'previous-case-2.json') and mini['scientific_status']=='passed' and mini['case_sha256']['case-2']==sha(root/'previous-mini-2.json')
    oseen=json.loads((root/'previous-oseen-run.json').read_text());assert oseen['status']=='completed' and oseen['scientific_status']=='failed' and oseen['outputs']['case-2.json']==sha(root/'previous-oseen-2.json')
    expected={'case-2','case-3','case-4','control-2','control-mini-2','control-oseen-2','audit'};assert set(rec['processes'])==expected
    for tag,row in rec['processes'].items():
        assert row==json.loads((root/f'{tag}.process.json').read_text()) and row['exit_code']==0 and row['stop_reason'] is None
        assert row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['output_bytes']<=256*1024*1024
        for stream in ('stdout','stderr'):assert sha(root/f'{tag}.{stream}')==row[f'{stream}_sha256']
    audit=json.loads((root/'audit.json').read_text());assert audit['audit_integrity']=='passed' and audit['scientific_status']==rec['scientific_status']
    row=run(out,'audit-repeat',[sys.executable,str(ROOT/'scripts/audit_tetra_oseen_grad_div.py'),str(root),str(out/'audit.json')]);assert row['exit_code']==0 and row['stop_reason'] is None and sha(out/'audit.json')==sha(root/'audit.json')
    result={'schema':'tetra-oseen-grad-div-verification-v1','status':'passed','scientific_status':rec['scientific_status'],'run_sha256':sha(root/'run.json'),'audit_sha256':rec['outputs']['audit.json'],'verifier_sha256':sha(Path(__file__)),'failed_scientific_checks':[k for k,v in audit['checks'].items() if not v],'limitations':'Selected sources are not complete dependency closure; one synthetic Oseen case does not establish general Navier-Stokes or clinical use.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
