#!/usr/bin/env python3
"""Run the predeclared N=44 selected-cut synthetic challenge."""
import json
import os
from pathlib import Path
import shutil
import sys

from run_selected_cut_scale import ROOT, SOURCES, CASE_LIMIT, FREE_MIN, RSS_LIMIT_KIB, WALL_LIMIT, run, save, sha


def main():
    if len(sys.argv) != 2: raise ValueError('usage: run_selected_cut_scale_large.py <new-output-directory>')
    out = Path(sys.argv[1]).resolve(); out.mkdir()
    binary = ROOT/'target/release/examples/selected_cut_scale'
    if not binary.is_file(): raise ValueError('build the release example first')
    sources = SOURCES + ['docs/selected-cut-scale-large-plan.md', 'scripts/run_selected_cut_scale_large.py']
    hashes = {}
    for name in sources:
        src=ROOT/name; dst=out/'sources'/name; dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(src,dst); hashes[name]=sha(dst)
    shutil.copyfile(binary,out/'selected_cut_scale');os.chmod(out/'selected_cut_scale',0o755)
    record={'schema':'selected-cut-scale-large-v1','clinical_validation':False,'source_sha256':hashes,
            'binary_sha256':sha(out/'selected_cut_scale'),
            'limits':{'wall_seconds':WALL_LIMIT,'rss_kib':RSS_LIMIT_KIB,'case_bytes':CASE_LIMIT,'free_bytes':FREE_MIN},
            'case':{'n':44,'status':'running'}}
    save(out,record);case=out/'n44'
    env=dict(os.environ,OPENBLAS_NUM_THREADS='1',OMP_NUM_THREADS='1',MKL_NUM_THREADS='1')
    row=record['case'];row['native']=run([str(out/'selected_cut_scale'),'44',str(case)],out,case,'n44-native',env)
    if row['native']['exit_code'] != 0 or row['native']['stop_reason']:
        row['status']='native_failed';save(out,record);return 1
    print('n44 native complete; starting independent audit',flush=True)
    row['audit']=run([sys.executable,str(ROOT/'scripts/audit_selected_cut_scale.py'),str(case),str(case/'audit.json')],out,case,'n44-audit',env)
    if row['audit']['exit_code'] != 0 or row['audit']['stop_reason']:
        row['status']='audit_failed';save(out,record);return 1
    audit=json.loads((case/'audit.json').read_text())
    if audit['status'] != 'passed' or audit['n'] != 44:
        row['status']='audit_failed';save(out,record);return 1
    row['audit_sha256']=sha(case/'audit.json');row['status']='passed'
    record['source_integrity']='passed' if all(sha(ROOT/name)==digest for name,digest in hashes.items()) else 'failed'
    save(out,record)
    if record['source_integrity'] != 'passed':return 1
    print('n44 native and independent audit passed',flush=True);return 0


if __name__ == '__main__':raise SystemExit(main())
