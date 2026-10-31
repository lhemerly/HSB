#!/usr/bin/env python3
"""Verify that the independent scale auditor rejects corrupted fixtures."""
import hashlib
import json
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

import numpy as np


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if len(sys.argv) != 3: raise ValueError('usage: test_audit_selected_cut_scale <n8-case> <new-result-file>')
    source, output = map(Path,sys.argv[1:]); root = Path(__file__).resolve().parents[1]
    auditor = root/'scripts/audit_selected_cut_scale.py'
    if json.loads((source/'summary.json').read_text())['n'] != 8: raise ValueError('expected n8 fixture')
    cases = ('selected', 'parent', 'weight', 'cap_pair', 'boundary', 'truncated')
    results = {}
    with tempfile.TemporaryDirectory(prefix='selected-cut-audit-guards-') as tmp:
        for name in cases:
            case = Path(tmp)/name; shutil.copytree(source,case,ignore=shutil.ignore_patterns('audit.json'))
            if name == 'selected':
                path=case/'selected.u32'; data=np.fromfile(path,'<u4'); data[0]=np.iinfo(np.uint32).max; data.tofile(path)
            elif name == 'parent':
                path=case/'domain-0-parents.u32'; data=np.fromfile(path,'<u4'); data[0]=np.iinfo(np.uint32).max; data.tofile(path)
            elif name == 'weight':
                path=case/'domain-0-weights.f64'; data=np.fromfile(path,'<f8'); data[0]=np.nan; data.tofile(path)
            elif name == 'cap_pair':
                path=case/'cap-pairs.u32'; data=np.fromfile(path,'<u4').reshape(-1,4); data[1]=data[0]; data.tofile(path)
            elif name == 'boundary':
                path=case/'domain-0-boundary.u32'; data=np.fromfile(path,'<u4').reshape(-1,4); index=np.flatnonzero(data[:,3]!=np.iinfo(np.uint32).max)[0]; data[index,3]=np.iinfo(np.uint32).max; data.tofile(path)
            else:
                path=case/'domain-0-cells.u32'; data=path.read_bytes(); path.write_bytes(data[:-1])
            result = Path(tmp)/(name+'-audit.json')
            proc = subprocess.run([sys.executable,str(auditor),str(case),str(result)],capture_output=True,timeout=30)
            results[name]={'exit_code':proc.returncode,'output_created':result.exists(),
                           'stderr_sha256':hashlib.sha256(proc.stderr).hexdigest()}
            if proc.returncode == 0 or result.exists(): raise RuntimeError('auditor accepted corrupt '+name)
    with output.open('x') as f:
        json.dump({'schema':'selected-cut-scale-audit-guards-v1','n':8,'auditor_sha256':sha(auditor),
                   'source_summary_sha256':sha(source/'summary.json'),'cases':results},f,indent=2,allow_nan=False);f.write('\n')
    print('six corrupted fixtures rejected')


if __name__ == '__main__': main()
