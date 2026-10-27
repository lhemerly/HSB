#!/usr/bin/env python3
"""Check that fixed-pressure cavity histories match the frozen prior run."""
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    baseline = Path('data/resistive-elastic-cavity-v1/trajectory.json')
    baseline_audit = Path('docs/evidence/resistive-elastic-cavity-audit.json')
    directory = Path('data/closed-elastic-reservoir-v1')
    directory.mkdir(parents=True, exist_ok=True)
    replay = directory/'fixed-pressure-replay.json'
    audit = directory/'fixed-pressure-replay-audit.json'
    recorded = json.loads(baseline_audit.read_text())['trajectory_sha256']
    if sha(baseline) != recorded:
        raise ValueError('prior fixed-pressure trajectory differs from its frozen audit')
    command = ['python3', 'scripts/audit_resistive_elastic_cavity.py', '--output', str(audit), '--trajectory', str(replay)]
    result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False)
    matched = result.returncode == 0 and sha(replay) == recorded
    report = {'schema':'hemo-resistive-fixed-pressure-replay-v1','command':command,
              'baseline_audit_sha256':sha(baseline_audit),'baseline_trajectory_sha256':recorded,
              'replay_trajectory_sha256':sha(replay) if replay.exists() else None,
              'replay_audit_sha256':sha(audit) if result.returncode == 0 and audit.exists() else None,
              'command_output_sha256':hashlib.sha256(result.stdout).hexdigest(),
              'exit_code':result.returncode,'bit_identical':matched}
    Path('docs/evidence/resistive-fixed-pressure-replay.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if matched else 1


if __name__ == '__main__':
    raise SystemExit(main())
