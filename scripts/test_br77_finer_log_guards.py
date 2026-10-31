#!/usr/bin/env python3
"""Check that the fine-run log auditor rejects missing and altered data."""
from pathlib import Path
import re
import subprocess
import sys
import tempfile

source = Path(sys.argv[1]).read_text()
audit = Path(__file__).with_name('audit_br77_finer_log.py')
def check(path, success):
    result = subprocess.run([sys.executable,str(audit),str(path)],capture_output=True,text=True)
    if (result.returncode == 0) != success:
        raise SystemExit(f'unexpected audit result: {result.stdout} {result.stderr}')

check(Path(sys.argv[1]),True)
with tempfile.TemporaryDirectory(prefix='heart-br77-log-guards-') as temp:
    root=Path(temp)
    missing='\n'.join(line for line in source.splitlines() if not line.startswith('BR77 slab projected=true spatial refinement=8 '))+'\n'
    altered, count = re.subn(r'(BR77 slab projected=true spatial refinement=8 [^\n]*far_common_s=\[)[^,]+',r'\g<1>1.0',source,count=1)
    if count != 1:
        raise SystemExit('could not create altered point')
    no_completion=source.replace('test paced_slab_spatial_refinement_projected_finer ... ok','test incomplete')
    for name,value in [('missing',missing),('altered',altered),('incomplete',no_completion)]:
        path=root/name
        path.write_text(value)
        check(path,False)
print('baseline passed; missing resolution, altered point and incomplete run rejected')
