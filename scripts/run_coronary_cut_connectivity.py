#!/usr/bin/env python3
"""Run bounded geometry-only exclusion connectivity on frozen cut cells."""
import argparse
import json
import os
import subprocess
import time
from pathlib import Path

import numpy as np

from coronary_cut_section import ROOT, sha

PLAN=Path('docs/coronary-cut-connectivity-plan.md')
FIELDS=Path('docs/evidence/coronary-cut-fields-result.json')
FIELDS_AUDIT=Path('docs/evidence/coronary-cut-fields-audit.json')
DISK_AUDIT=Path('docs/evidence/native-section-disk-selection-audit.json')
PRIOR_ARCHIVE=Path('docs/evidence/native-section-disk-selection-archive.json')


def main():
    parser=argparse.ArgumentParser();parser.add_argument('--binary',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    fields=json.loads(FIELDS.read_text());audit=json.loads(FIELDS_AUDIT.read_text());disk=json.loads(DISK_AUDIT.read_text());arch=json.loads(PRIOR_ARCHIVE.read_text());prep=json.loads((ROOT/'preparation.json').read_text())
    assert audit['passed'] and audit['diagnostic_sha256']==sha(FIELDS) and disk['passed'] and all(x['set_equal'] for x in disk['cases'])
    assert sha(arch['archive'])==arch['sha256'] and disk['prior_archive_sha256']==sha('data/native-coronary-section-replay-v1.tar.gz')
    for path,h in fields['input_sha256'].items():assert sha(path)==h
    source=ROOT/'native-source.vtu';assert sha(source)==prep['output_sha256']['native-source.vtu']
    excluded=sorted({v['cell'] for case in fields['cases'] for v in case['polygons']});assert len(excluded)==3580
    with np.load(ROOT/'mesh.npz',allow_pickle=False) as f:
        faces=f['boundary_faces'];labels=f['boundary_labels']
    assert faces.shape==(221382,3) and labels.shape==(len(faces),) and np.all(faces[:,:-1]<=faces[:,1:])
    ports=[p['label'] for p in prep['ports']];assert sorted(ports)==list(range(2,28))
    request={'schema':'hemo-tetra-exclusion-reference-v1','source_units_status':'declared_unverified','metres_per_source_unit':.01,
             'wall_label':prep['wall_label'],'boundary_faces':np.column_stack((faces,labels)).tolist(),'ports':ports,'excluded_cells':excluded}
    req=args.output/'request.json';req.write_text(json.dumps(request,separators=(',',':'))+'\n')
    command=[str(args.binary.resolve()),str(source),str(req),str(args.output/'result')];began=time.monotonic();timeout=False;rss_exceeded=False
    with (args.output/'native.stdout').open('xb') as out,(args.output/'native.stderr').open('xb') as err:
        proc=subprocess.Popen(command,stdout=out,stderr=err,env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1'))
        while True:
            pid,status,usage=os.wait4(proc.pid,os.WNOHANG)
            if pid:break
            try:
                for line in Path(f'/proc/{proc.pid}/status').read_text().splitlines():
                    if line.startswith('VmRSS:') and int(line.split()[1])>5*1024*1024:rss_exceeded=True
            except FileNotFoundError:pass
            timeout=time.monotonic()-began>300
            if timeout or rss_exceeded:
                try:proc.kill()
                except ProcessLookupError:pass
            time.sleep(.05)
    rc=os.waitstatus_to_exitcode(status);result=args.output/'result';outputs={p.name:sha(p) for p in result.iterdir()} if result.exists() else {}
    sources=[PLAN,Path(__file__),Path('scripts/audit_coronary_cut_connectivity.py'),Path('crates/hemo-fields/examples/tetra_exclusion_reference.rs'),
             Path('crates/hemo-geom/src/lib.rs'),Path('crates/hemo-geom/src/tetra_exclusion_graph.rs'),Path('crates/hemo-geom/src/tetra_port_graph.rs'),
             Path('crates/hemo-geom/tests/tetra_exclusion_graph.rs'),Path('Cargo.lock')]
    run={'schema':'coronary-cut-connectivity-run-v1','command':command,'exit_code':rc,'timeout':timeout,'rss_exceeded':rss_exceeded,'peak_rss_kib':usage.ru_maxrss,
         'wall_seconds':time.monotonic()-began,'total_wall_seconds':time.monotonic()-start,'source_sha256':{str(p):sha(p) for p in sources},
         'input_sha256':{str(p):sha(p) for p in (FIELDS,FIELDS_AUDIT,DISK_AUDIT,PRIOR_ARCHIVE,ROOT/'preparation.json',ROOT/'mesh.npz',source)},
         'binary_sha256':sha(args.binary),'request_sha256':sha(req),'stdout_sha256':sha(args.output/'native.stdout'),'stderr_sha256':sha(args.output/'native.stderr'),'outputs':outputs}
    (args.output/'run.json').write_text(json.dumps(run,indent=2)+'\n');print(json.dumps({'exit_code':rc,'timeout':timeout,'rss_exceeded':rss_exceeded,'wall_seconds':run['wall_seconds'],'peak_rss_kib':usage.ru_maxrss}))
    if rc or timeout or rss_exceeded:raise RuntimeError(f'run failed; evidence retained at {args.output}')


if __name__=='__main__':main()
