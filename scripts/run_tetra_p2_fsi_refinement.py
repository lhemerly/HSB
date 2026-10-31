#!/usr/bin/env python3
"""Freeze and independently audit a coupled ALE time-refinement experiment."""
import json
import os
import shutil
import sys
from pathlib import Path

from sparse_reservoir_limited import run, sha

ROOT = Path(__file__).resolve().parents[1]


def main():
    out = Path(sys.argv[1]).resolve()
    out.mkdir()
    names = {'Cargo.toml','Cargo.lock','scripts/sparse_reservoir_limited.py',
             'scripts/audit_tetra_oseen_volume.py','scripts/audit_tetra_p2.py',
             'scripts/audit_tetra_p2_duct.py','scripts/audit_tetra_p2_reaction.py','scripts/audit_tetra_p2_fsi_refinement.py',
             'scripts/compare_tetra_p2_fsi_schemes.py',
             'scripts/run_tetra_p2_fsi_refinement.py'}
    for crate in ('hemo-core','hemo-geom','hemo-fields','hemo-mechanics','hemo-coupling',
                  'hemo-solver-0d','hemo-solver-1d','hemo-solver-3d'):
        for path in (ROOT/'crates'/crate).rglob('*'):
            if path.is_file() and (path.suffix in ('.rs','.wgsl') or path.name=='Cargo.toml'):
                names.add(str(path.relative_to(ROOT)))
    hashes = {}
    for name in sorted(names):
        dest = out/'sources'/name
        dest.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(ROOT/name,dest)
        hashes[name] = sha(dest)
    shutil.copyfile(ROOT/'target/release/examples/tetra_p2_fsi_refinement',out/'binary')
    os.chmod(out/'binary',0o755)
    record = {'schema':'tetra-p2-fsi-scheme-comparison-run-v1','status':'running','source_sha256':hashes,
              'binary_sha256':sha(out/'binary'),'processes':{},
              'scope':'selected workspace source snapshot; external dependencies and toolchain are not frozen'}

    def save():
        temp = out/'run.json.tmp'
        temp.write_text(json.dumps(record,indent=2,allow_nan=False)+'\n')
        temp.replace(out/'run.json')

    save()
    for tag,command in (
        ('fixture-midpoint',[str(out/'binary'),str(out/'midpoint.json'),'midpoint']),
        ('audit-midpoint',[sys.executable,str(out/'sources/scripts/audit_tetra_p2_fsi_refinement.py'),
                  str(out/'midpoint.json'),str(out/'midpoint-audit.json')]),
        ('fixture-backward',[str(out/'binary'),str(out/'backward.json'),'backward-euler']),
        ('audit-backward',[sys.executable,str(out/'sources/scripts/audit_tetra_p2_fsi_refinement.py'),
                  str(out/'backward.json'),str(out/'backward-audit.json')]),
        ('comparison',[sys.executable,str(out/'sources/scripts/compare_tetra_p2_fsi_schemes.py'),
                  str(out/'midpoint-audit.json'),str(out/'backward-audit.json'),str(out/'comparison.json')]),
    ):
        record['processes'][tag] = run(out,tag,command)
        save()
        process = record['processes'][tag]
        if process['exit_code'] != 0 or process['stop_reason'] is not None:
            record['status'] = tag+'_failed'
            save()
            return 1
    audit = json.loads((out/'comparison.json').read_text())
    record['scientific_status'] = audit['status']
    record['outputs'] = {name:sha(out/name) for name in ('midpoint.json','midpoint-audit.json',
        'backward.json','backward-audit.json','comparison.json')}
    record['source_integrity'] = all(sha(ROOT/name)==digest for name,digest in hashes.items())
    record['status'] = 'completed' if record['source_integrity'] else 'failed'
    save()
    print(json.dumps({'status':record['status'],'audit':audit}),flush=True)
    return 0 if record['status']=='completed' and audit['status']=='passed' else 1


if __name__=='__main__':
    raise SystemExit(main())
