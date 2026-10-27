#!/usr/bin/env python3
"""Run a bounded automatic disk-selection replay against frozen sections."""
import argparse
import json
import os
import resource
import subprocess
import time
from pathlib import Path

from coronary_cut_section import ROOT, sha

FIELDS = Path('docs/evidence/coronary-cut-fields-result.json')
FIELDS_AUDIT = Path('docs/evidence/coronary-cut-fields-audit.json')
SECTIONS = Path('docs/evidence/coronary-cut-section-result.json')
NATIVE_CHECKS = Path('docs/evidence/native-interior-section-checks.json')
PLAN = Path('docs/native-section-disk-selection-plan.md')


def main():
    parser=argparse.ArgumentParser(); parser.add_argument('--binary',type=Path,required=True);parser.add_argument('--output',type=Path,required=True);args=parser.parse_args()
    args.output.mkdir(parents=True,exist_ok=False); start=time.monotonic()
    fields=json.loads(FIELDS.read_text()); audit=json.loads(FIELDS_AUDIT.read_text()); geometry=json.loads(SECTIONS.read_text()); prep=json.loads((ROOT/'preparation.json').read_text())
    assert audit['passed'] and audit['diagnostic_sha256']==sha(FIELDS)
    assert fields['section_sha256']==sha(SECTIONS) and fields['original_full_volume_gates_remain_failed']
    native=json.loads(NATIVE_CHECKS.read_text())
    for path,h in native['source_sha256'].items():
        if path != 'crates/hemo-fields/src/lib.rs': assert sha(path)==h
    for path,h in fields['input_sha256'].items(): assert sha(path)==h
    source=ROOT/'native-source.vtu';assert sha(source)==prep['output_sha256']['native-source.vtu']
    assert fields['source_steps']==[10020,10520,11020]
    request={'schema':'hemo-interior-disk-reference-v1','source_units_status':'declared_unverified',
             'metres_per_source_unit':.01,'velocity_to_m_s':.01,'pressure_to_pa':.1,
             'snapshots':[{'id':str(t),'velocity_array':f'velocity_{t}','pressure_array':f'pressure_{t}'} for t in fields['source_steps']],
             'sections':[]}
    for case in fields['cases']:
        geom=next(x for x in geometry['cases'] if x['name']==case['name'])
        assert geom['accepted'] and len(case['polygons'])>0
        cells=[p['cell'] for p in case['polygons']];assert len(set(cells))==len(cells)
        request['sections'].append({'name':case['name'],'origin_source':geom['center_source'],'normal':geom['normal'],'tolerance_source':1e-10,'radius_source':geom['selection_radius_source'],'cells':cells})
    path=args.output/'request.json';path.write_text(json.dumps(request,indent=2)+'\n')
    cmd=[str(args.binary.resolve()),str(source),str(path),str(args.output/'native.json')]
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    began=time.monotonic();timeout=False;rss_exceeded=False
    with (args.output/'native.stdout').open('xb') as out,(args.output/'native.stderr').open('xb') as err:
        proc=subprocess.Popen(cmd,stdout=out,stderr=err,env=env)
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
    rc=os.waitstatus_to_exitcode(status)
    sources=[PLAN,Path(__file__),Path('scripts/audit_native_section_disk_selection.py'),Path('crates/hemo-fields/examples/interior_disk_reference.rs'),
             Path('crates/hemo-fields/src/interior_section.rs'),Path('crates/hemo-fields/src/section_selection.rs'),Path('crates/hemo-fields/src/lib.rs'),Path('crates/hemo-fields/tests/section_selection.rs'),Path('Cargo.lock')]
    run={'schema':'native-section-disk-selection-run-v1','command':cmd,'exit_code':rc,'timeout':timeout,'rss_exceeded':rss_exceeded,
         'peak_rss_kib':usage.ru_maxrss,'wall_seconds':time.monotonic()-began,'total_wall_seconds':time.monotonic()-start,
         'source_sha256':{str(p):sha(p) for p in sources},'binary_sha256':sha(args.binary),
         'input_sha256':{str(p):sha(p) for p in (FIELDS,FIELDS_AUDIT,SECTIONS,NATIVE_CHECKS,ROOT/'preparation.json',source)},
         'request_sha256':sha(path),'stdout_sha256':sha(args.output/'native.stdout'),'stderr_sha256':sha(args.output/'native.stderr'),
         'output_sha256':sha(args.output/'native.json') if (args.output/'native.json').exists() else None}
    (args.output/'run.json').write_text(json.dumps(run,indent=2)+'\n');print(json.dumps({'exit_code':rc,'timeout':timeout,'rss_exceeded':rss_exceeded,'wall_seconds':run['wall_seconds'],'peak_rss_kib':usage.ru_maxrss}))
    if rc or timeout or rss_exceeded:raise RuntimeError(f'native run failed, evidence retained at {args.output}')


if __name__=='__main__':main()
