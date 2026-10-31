#!/usr/bin/env python3
"""Reconcile the frozen Oseen volume diagnostic and repeat quadrature."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    base=Path(sys.argv[1]).resolve();diagnostic=Path(sys.argv[2]).resolve();out=Path(sys.argv[3]).resolve();out.mkdir();rec=json.loads((base/'run.json').read_text());assert rec['status']=='completed' and rec['scientific_status']=='failed'
    for name,h in rec['outputs'].items():assert sha(base/name)==h
    row=json.loads((diagnostic/'diagnostic.process.json').read_text());assert row['exit_code']==0 and row['stop_reason'] is None and row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['output_bytes']<=256*1024*1024
    for stream in ('stdout','stderr'):assert sha(diagnostic/f'diagnostic.{stream}')==row[f'{stream}_sha256']
    assert json.loads((diagnostic/'result.json').read_text())['status']=='qualified'
    repeat=run(out,'repeat',[sys.executable,str(ROOT/'scripts/audit_tetra_oseen_volume.py'),str(base),str(out/'result.json')]);assert repeat['exit_code']==0 and repeat['stop_reason'] is None and sha(out/'result.json')==sha(diagnostic/'result.json')
    result={'schema':'tetra-oseen-volume-verification-v1','status':'passed','original_scientific_status':'failed','campaign_sha256':sha(base/'run.json'),'diagnostic_sha256':sha(diagnostic/'result.json'),'diagnostic_script_sha256':sha(ROOT/'scripts/audit_tetra_oseen_volume.py'),'plan_sha256':sha(ROOT/'docs/tetra-oseen-volume-diagnostic-plan.md'),'verifier_sha256':sha(Path(__file__)),'limitations':'Post-hoc synthetic volume quadrature; not an acceptance test or validation on anatomy.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
