#!/usr/bin/env python3
"""Reconcile selected sources and recorded bounded P2 multiscale runs."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    root=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir();rec=json.loads((root/'run.json').read_text())
    assert rec['schema']=='p2-multiscale-checks-v1' and rec['status']=='completed' and rec['source_integrity']
    for name,h in rec['source_sha256'].items():
        p=Path(name);assert not p.is_absolute() and '..' not in p.parts and sha(ROOT/p)==sha(root/'sources'/p)==h,name
    assert sha(root/'binary')==rec['binary_sha256'] and set(rec['processes'])=={'default','restart','refinement'}
    for tag,row in rec['processes'].items():
        assert row==json.loads((root/f'{tag}.process.json').read_text()) and row['exit_code']==0 and row['stop_reason'] is None and row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['output_bytes']<=256*1024*1024
        for stream in ('stdout','stderr'):assert sha(root/f'{tag}.{stream}')==row[f'{stream}_sha256']
    assert rec['default_high_pressure']=='second_step_resource_limit' and rec['restart_128']=='two_steps_passed'
    assert 'high-pressure lagged second step exceeded tetra GMRES iterations' in (root/'default.stderr').read_text() and 'restart-128 second step: passed' in (root/'restart.stderr').read_text()
    result={'schema':'p2-multiscale-verification-v1','status':'passed','run_sha256':sha(root/'run.json'),'verifier_sha256':sha(Path(__file__)),'default_high_pressure':rec['default_high_pressure'],'restart_128':rec['restart_128'],'limitations':'Integrity verification does not independently rebuild the binary or establish general or clinical validity.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
