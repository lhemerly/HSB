#!/usr/bin/env python3
"""Reconcile the frozen exact-load counterfactual and repeat it."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    base=Path(sys.argv[1]).resolve();diag=Path(sys.argv[2]).resolve();out=Path(sys.argv[3]).resolve();out.mkdir();rec=json.loads((base/'run.json').read_text());assert rec['status']=='completed' and rec['scientific_status']=='failed'
    for name,h in rec['outputs'].items():assert sha(base/name)==h
    process=json.loads((diag/'diagnostic.process.json').read_text());assert process['exit_code']==0 and process['stop_reason'] is None and process['wall_seconds']<=120 and process['peak_rss_kib']<=2*1024*1024 and process['output_bytes']<=256*1024*1024
    for stream in ('stdout','stderr'):assert sha(diag/f'diagnostic.{stream}')==process[f'{stream}_sha256']
    assert json.loads((diag/'result.json').read_text())['status']=='qualified'
    repeat=run(out,'repeat',[sys.executable,str(ROOT/'scripts/diagnose_tetra_oseen_source.py'),str(base),str(out/'result.json')]);assert repeat['exit_code']==0 and repeat['stop_reason'] is None and sha(out/'result.json')==sha(diag/'result.json')
    files=['scripts/diagnose_tetra_oseen_source.py','scripts/audit_tetra_oseen.py','scripts/audit_tetra_oseen_volume.py','docs/tetra-oseen-source-diagnostic-plan.md']
    result={'schema':'tetra-oseen-source-diagnostic-verification-v1','status':'passed','previous_scientific_status':'failed','campaign_sha256':sha(base/'run.json'),'diagnostic_sha256':sha(diag/'result.json'),'source_sha256':{n:sha(ROOT/n) for n in files},'verifier_sha256':sha(Path(__file__)),'limitations':'Retrospective synthetic counterfactual, not a production solver or proof of cause.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
