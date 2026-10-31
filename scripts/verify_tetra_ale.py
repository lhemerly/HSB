#!/usr/bin/env python3
"""Reconcile ALE snapshots and independently repeat its numerical audit."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    root=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir();rec=json.loads((root/'run.json').read_text());assert rec['schema']=='tetra-ale-run-v1' and rec['status']=='completed' and rec['source_integrity']
    for name,h in rec['source_sha256'].items():
        p=Path(name);assert not p.is_absolute() and '..' not in p.parts and sha(ROOT/p)==sha(root/'sources'/p)==h,name
    assert sha(root/'binary')==rec['binary_sha256']
    for key,path in {'p2':'tetra-p2-v3/run.json','duct':'tetra-p2-duct-v1/run.json','multiscale':'tetra-p2-multiscale-v1/run.json'}.items():assert sha(root/f'prior-{key}.json')==rec['prior_sha256'][key]==sha(ROOT.parent/'validation'/path)
    for name,h in rec['outputs'].items():assert sha(root/name)==h
    for tag,row in rec['processes'].items():
        assert row==json.loads((root/f'{tag}.process.json').read_text()) and row['exit_code']==0 and row['stop_reason'] is None and row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['output_bytes']<=256*1024*1024
        for stream in ('stdout','stderr'):assert sha(root/f'{tag}.{stream}')==row[f'{stream}_sha256']
    assert set(rec['processes'])=={'fixture','audit'}
    repeat=run(out,'audit-repeat',[sys.executable,str(ROOT/'scripts/audit_tetra_ale.py'),str(root/'fixture.json'),str(out/'audit.json')]);assert repeat['exit_code']==0 and repeat['stop_reason'] is None and sha(out/'audit.json')==rec['outputs']['audit.json']
    audit=json.loads((root/'audit.json').read_text());assert audit['status']==rec['scientific_status']
    result={'schema':'tetra-ale-verification-v1','status':'passed','scientific_status':rec['scientific_status'],'run_sha256':sha(root/'run.json'),'audit_sha256':rec['outputs']['audit.json'],'verifier_sha256':sha(Path(__file__)),'limitations':'Selected source snapshot is not a complete dependency closure; one manufactured case is not clinical or FSI validation.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
