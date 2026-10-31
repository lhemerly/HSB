#!/usr/bin/env python3
"""Reconcile a periodic reference run against saved process and file hashes."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    run_dir=Path(sys.argv[1]).resolve();out=Path(sys.argv[2]);record=json.loads((run_dir/'run.json').read_text());audit=json.loads((run_dir/'audit.json').read_text())
    assert record['schema']=='periodic-flow-run-v1' and record['status']=='passed'
    for name,digest in record['source_sha256'].items():assert sha(ROOT/name)==digest,name
    for name,digest in record['artifact_sha256'].items():assert sha(run_dir/name)==digest,name
    assert sha(run_dir/'binary')==record['binary_sha256']
    assert audit['status']=='passed' and all(audit['checks'].values())
    for name,process in record['processes'].items():
        saved=json.loads((run_dir/f'{name}.process.json').read_text())
        assert saved==process and process['exit_code']==0 and process['stop_reason'] is None
        assert process['wall_seconds']<=120 and process['peak_rss_kib']<=2*1024*1024 and process['output_bytes']<=256*1024*1024
        assert sha(run_dir/f'{name}.stdout')==process['stdout_sha256'] and sha(run_dir/f'{name}.stderr')==process['stderr_sha256']
    result={'schema':'periodic-flow-verification-v1','status':'passed','run_sha256':sha(run_dir/'run.json'),'audit_sha256':sha(run_dir/'audit.json'),'verifier_sha256':sha(Path(__file__)),'case_count':5,'process_count':len(record['processes']),'limitations':record['limitations']}
    with out.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
