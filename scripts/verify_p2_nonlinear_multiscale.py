#!/usr/bin/env python3
"""Check source snapshots, prior verdict and bounded process records."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    root=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]).resolve();out.mkdir();rec=json.loads((root/'run.json').read_text());assert rec['schema']=='p2-nonlinear-multiscale-checks-v1' and rec['status']=='completed' and rec['source_integrity']
    for name,h in rec['source_sha256'].items():
        p=Path(name);assert not p.is_absolute() and '..' not in p.parts and sha(ROOT/p)==sha(root/'sources'/p)==h,name
    assert sha(root/'binary')==rec['binary_sha256'] and sha(root/'prior-run.json')==rec['prior_sha256'] and sha(ROOT.parent/'validation/tetra-p2-multiscale-v1/run.json')==rec['prior_sha256']
    assert json.loads((root/'prior-run.json').read_text())['default_high_pressure']=='second_step_resource_limit'
    assert set(rec['processes'])=={'nonlinear','refinement','lagged_regression'}
    for tag,row in rec['processes'].items():
        assert row==json.loads((root/f'{tag}.process.json').read_text()) and row['exit_code']==0 and row['stop_reason'] is None and row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['output_bytes']<=256*1024*1024
        for stream in ('stdout','stderr'):assert sha(root/f'{tag}.{stream}')==row[f'{stream}_sha256']
    assert 'nonlinear pressure-flow second difference' in (root/'nonlinear.stderr').read_text() and 'high-pressure lagged second step exceeded tetra GMRES iterations' in (root/'lagged_regression.stderr').read_text()
    result={'schema':'p2-nonlinear-multiscale-verification-v1','status':'passed','run_sha256':sha(root/'run.json'),'verifier_sha256':sha(Path(__file__)),'limitations':'Integrity verification does not independently rebuild the binary or establish general or clinical validity.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
