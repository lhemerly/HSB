"""Check image/circulation report identities on an existing synthetic case.

Usage: python3 scripts/check_image_circulation_report.py BINARY SEG MESH ELECTRICAL DYNAMICS CIRCULATION
Uses temporary hard links or copies; replaces files before alteration.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path
if len(sys.argv) != 7 or not __debug__:
    raise SystemExit(__doc__)
binary, *sources = [Path(s).resolve() for s in sys.argv[1:]]
with tempfile.TemporaryDirectory(prefix='heart-image-circulation-test-') as tmp:
    root = Path(tmp)
    def link_or_copy(src, dst):
        try:
            os.link(src, dst)
        except OSError:
            shutil.copy2(src, dst)
    for name, source in zip(('seg','mesh','electrical','dynamics','circulation'), sources):
        shutil.copytree(source, root/name, copy_function=link_or_copy)
    def invoke(label, extra=()):
        output = root/label
        result = subprocess.run([binary, 'image-case-report', '--segmentation',root/'seg','--mesh',root/'mesh','--electrical',root/'electrical','--dynamics',root/'dynamics','--circulation-run',root/'circulation','--output',output,*extra], capture_output=True, text=True)
        return result, output
    def replace(path, data):
        path.unlink()
        path.write_bytes(data)
    result, output = invoke('valid')
    assert result.returncode == 0, result.stderr
    report = json.loads((output/'image-case.json').read_text())
    assert report['status'] == 'linked' and report['pressure']['kind'] == 'svzerod-circulation'
    assert report['pressure']['field'] == 'pressure:left_ventricle:aortic'
    for label, path in [('source',root/'circulation/source.json'), ('csv',root/'circulation/output.csv'), ('frame',root/'dynamics/frames/frame-001.vtu'), ('config',root/'dynamics/config.json')]:
        original = path.read_bytes()
        replace(path, original + b'altered')
        result, output = invoke('bad-'+label)
        assert result.returncode != 0 and not output.exists(), (label,result.stdout,result.stderr)
        replace(path, original)
    receipt_path = root/'dynamics/run.json'
    original = receipt_path.read_bytes()
    for label, key, value in [('field','field','pressure:sys_artery:J2'), ('mapping','time_scale_s_per_unit',2.0)]:
        receipt = json.loads(original)
        receipt['circulation_traction'][key] = value
        replace(receipt_path, json.dumps(receipt).encode())
        result, output = invoke('bad-'+label)
        assert result.returncode != 0 and not output.exists(), (label,result.stdout,result.stderr)
        replace(receipt_path, original)
    result, output = invoke('both-sources', ('--pressure-data', root/'circulation/output.csv'))
    assert result.returncode != 0 and not output.exists()
    print('valid 0D case linked; altered source, CSV, frame, config, field and mapping, and simultaneous pressure sources rejected')
