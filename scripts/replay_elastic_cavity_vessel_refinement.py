#!/usr/bin/env python3
"""Check the previous vessel-grid trajectory and selected source provenance."""
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    root=Path('data/elastic-cavity-network-energy-v1');root.mkdir(parents=True,exist_ok=True)
    archive=Path('data/elastic-cavity-vessel-refinement-v1/trajectory.json')
    prior=Path('docs/evidence/elastic-cavity-vessel-refinement.json')
    source_record=Path('docs/evidence/elastic-cavity-vessel-refinement-checks.json')
    prior_data=json.loads(prior.read_text()); checks=json.loads(source_record.read_text())
    recorded=prior_data['trajectory_sha256']
    source_results={}
    for path,digest in checks['selected_source_sha256'].items():
        raw=Path(path).read_bytes()
        if path=='crates/hemo-coupling/Cargo.toml':
            addition=b'\n[[example]]\nname = "elastic_cavity_network_energy"\nrequired-features = ["elastic-cavity"]\n'
            if not raw.endswith(addition): raise ValueError('unexpected Cargo manifest change')
            raw=raw[:-len(addition)]
        source_results[path]=hashlib.sha256(raw).hexdigest()==digest
    cmd=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example','elastic_cavity_vessel_refinement']
    result=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False)
    replay=root/'prior-vessel-replay.json';replay.write_bytes(result.stdout)
    (root/'prior-vessel-replay-stderr.log').write_bytes(result.stderr)
    passed=(result.returncode==0 and prior_data['passed'] and checks['all_checks_passed'] and
            recorded==sha(archive)==sha(replay) and all(source_results.values()))
    report={'schema':'hemo-elastic-cavity-network-energy-prior-replay-v1','command':cmd,'exit_code':result.returncode,
        'prior_audit_sha256':sha(prior),'prior_checks_sha256':sha(source_record),
        'recorded_trajectory_sha256':recorded,'archive_sha256':sha(archive),'replay_sha256':sha(replay),
        'selected_source_checks':source_results,'manifest_adjustment':'remove only added energy example stanza before comparison',
        'passed':passed}
    Path('docs/evidence/elastic-cavity-network-energy-prior-replay.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2));return 0 if passed else 1


if __name__=='__main__':
    raise SystemExit(main())
