#!/usr/bin/env python3
"""Compare eight existing synthetic cavity trajectories with current behavior."""
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    root=Path('data/vessel-energy-decomposition-v1');root.mkdir(parents=True,exist_ok=True)
    cases=[
      ('fixed','resistive_elastic_cavity_fixture','data/resistive-elastic-cavity-v1/trajectory.json','docs/evidence/resistive-elastic-cavity-audit.json'),
      ('closed','closed_elastic_reservoir_fixture','data/closed-elastic-reservoir-v1/trajectory.json','docs/evidence/closed-elastic-reservoir-audit.json'),
      ('exchange','elastic_cavity_exchange_refinement','data/elastic-cavity-exchange-refinement-v1/trajectory.json','docs/evidence/elastic-cavity-exchange-refinement.json'),
      ('vessel','elastic_cavity_vessel_refinement','data/elastic-cavity-vessel-refinement-v1/trajectory.json','docs/evidence/elastic-cavity-vessel-refinement.json'),
      ('energy','elastic_cavity_network_energy','data/elastic-cavity-network-energy-v1/trajectory.json','docs/evidence/elastic-cavity-network-energy.json'),
      ('stage','cavity_stage_energy_fixture','data/cavity-stage-energy-v1/trajectory.json','docs/evidence/cavity-stage-energy-audit.json'),
      ('kinetic','cavity_stage_kinetic_fixture','data/cavity-stage-kinetic-v1/trajectory.json','docs/evidence/cavity-stage-kinetic-audit.json'),
      ('vessel_stage','cavity_vessel_stage_energy_fixture','data/cavity-vessel-stage-energy-v1/trajectory.json','docs/evidence/cavity-vessel-stage-energy-audit.json')]
    records=[]
    for name,example,archive,audit in cases:
        baseline=json.loads(Path(audit).read_text())['trajectory_sha256']
        cmd=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example',example]
        result=subprocess.run(cmd,stdout=subprocess.PIPE,stderr=subprocess.PIPE,check=False)
        replay=root/(name+'-replay.json');replay.write_bytes(result.stdout)
        (root/(name+'-replay-stderr.log')).write_bytes(result.stderr)
        records.append({'name':name,'command':cmd,'exit_code':result.returncode,
            'baseline_audit_sha256':sha(audit),'recorded_sha256':baseline,'archive_sha256':sha(archive),
            'replay_sha256':sha(replay),'passed':result.returncode==0 and baseline==sha(archive)==sha(replay)})
    report={'schema':'hemo-vessel-energy-decomposition-replays-v1','cases':records,'passed':all(r['passed'] for r in records)}
    Path('docs/evidence/vessel-energy-decomposition-replays.json').write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2));return 0 if report['passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
