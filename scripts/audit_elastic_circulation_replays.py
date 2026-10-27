#!/usr/bin/env python3
"""Compare both earlier frozen trajectories with current solver replays."""
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    directory = Path('data/elastic-cavity-circulation-v1')
    directory.mkdir(parents=True, exist_ok=True)
    cases = [
        ('fixed_pressure', 'data/resistive-elastic-cavity-v1/trajectory.json',
         'docs/evidence/resistive-elastic-cavity-audit.json',
         'scripts/audit_resistive_elastic_cavity.py'),
        ('closed_reservoir', 'data/closed-elastic-reservoir-v1/trajectory.json',
         'docs/evidence/closed-elastic-reservoir-audit.json',
         'scripts/audit_closed_elastic_reservoir.py'),
    ]
    results = []
    for name, baseline, baseline_audit, script in cases:
        replay = directory/(name+'-replay.json')
        audit = directory/(name+'-replay-audit.json')
        recorded = json.loads(Path(baseline_audit).read_text())['trajectory_sha256']
        actual = sha(baseline)
        command = ['python3', script, '--output', str(audit), '--trajectory', str(replay)]
        result = subprocess.run(command, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, check=False)
        (directory/(name+'-replay.log')).write_bytes(result.stdout)
        replay_sha = sha(replay) if result.returncode == 0 and replay.exists() else None
        results.append({'case': name, 'command': command, 'exit_code': result.returncode,
                        'baseline_audit_sha256': sha(baseline_audit), 'recorded_sha256': recorded,
                        'baseline_sha256': actual, 'replay_sha256': replay_sha,
                        'replay_audit_sha256': sha(audit) if replay_sha else None,
                        'output_sha256': hashlib.sha256(result.stdout).hexdigest(),
                        'bit_identical': result.returncode == 0 and recorded == actual == replay_sha})
    report = {'schema': 'hemo-elastic-cavity-circulation-replays-v1', 'cases': results,
              'passed': all(case['bit_identical'] for case in results)}
    Path('docs/evidence/elastic-cavity-circulation-replays.json').write_text(json.dumps(report, indent=2)+'\n')
    print(json.dumps(report, indent=2))
    return 0 if report['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
