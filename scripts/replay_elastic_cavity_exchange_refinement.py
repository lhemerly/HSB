#!/usr/bin/env python3
"""Compare the earlier exchange trajectory to its frozen audited bytes."""
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    directory=Path('data/elastic-cavity-vessel-refinement-v1')
    directory.mkdir(parents=True,exist_ok=True)
    prior=Path('docs/evidence/elastic-cavity-exchange-refinement.json')
    frozen=Path('data/elastic-cavity-exchange-refinement-v1/trajectory.json')
    replay=directory/'prior-exchange-replay.json'
    recorded=json.loads(prior.read_text())['trajectory_sha256']
    (directory/'prior-exchange-audit.json').write_bytes(prior.read_bytes())
    cmd=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example','elastic_cavity_exchange_refinement']
    result=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False)
    replay.write_bytes(result.stdout)
    (directory/'prior-exchange-replay-stderr.log').write_bytes(result.stderr)
    report={'schema':'hemo-elastic-cavity-vessel-prior-replay-v1','command':cmd,'exit_code':result.returncode,
        'baseline_audit_sha256':sha(prior),'recorded_trajectory_sha256':recorded,
        'baseline_trajectory_sha256':sha(frozen),'replay_trajectory_sha256':sha(replay),
        'passed':result.returncode==0 and recorded==sha(frozen)==sha(replay)}
    Path('docs/evidence/elastic-cavity-vessel-prior-replay.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if report['passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
