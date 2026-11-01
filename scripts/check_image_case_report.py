"""Exercise image-case identity checks on an existing synthetic case.

Usage: python3 check_image_case_report.py BINARY SEGMENTATION MESH ELECTRICAL DYNAMICS PRESSURE.csv
Uses temporary copies or hard links, replacing files before altering them.
"""
import json
import os
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

if len(sys.argv) != 7:
    raise SystemExit(__doc__)
binary, segmentation, mesh, electrical, dynamics, pressure = map(lambda x: Path(x).resolve(), sys.argv[1:])
with tempfile.TemporaryDirectory(prefix='heart-image-case-test-') as tmp:
    root = Path(tmp)
    def link_or_copy(src, dst):
        try:
            os.link(src, dst)
        except OSError:
            shutil.copy2(src, dst)
    for name, source in [('seg', segmentation), ('mesh', mesh), ('electric', electrical), ('dynamic', dynamics)]:
        shutil.copytree(source, root / name, copy_function=link_or_copy)
    pressure_copy = root / 'pressure.csv'
    shutil.copyfile(pressure, pressure_copy)
    def invoke(label):
        output = root / label
        result = subprocess.run([binary, 'image-case-report', '--segmentation', root / 'seg', '--mesh', root / 'mesh', '--electrical', root / 'electric', '--dynamics', root / 'dynamic', '--pressure-data', pressure_copy, '--output', output], capture_output=True, text=True)
        return result, output
    def replace(path, data):
        path.unlink()
        path.write_bytes(data)
    result, output = invoke('valid')
    assert result.returncode == 0, result.stderr
    report = json.loads((output / 'image-case.json').read_text())
    assert report['status'] == 'linked' and report['mechanics']['frames'] == 101
    for label, path in [('mask', root / 'seg/mask.nrrd'), ('frame', root / 'dynamic/frames/frame-001.vtu'), ('pressure', pressure_copy)]:
        original = path.read_bytes()
        replace(path, original + b'altered')
        result, output = invoke('bad-' + label)
        assert result.returncode != 0 and not output.exists(), (label, result.stdout, result.stderr)
        replace(path, original)
    receipt = root / 'dynamic/run.json'
    original = receipt.read_bytes()
    data = json.loads(original)
    data['frames'][1]['file'] = '../../escape.vtu'
    replace(receipt, json.dumps(data).encode())
    result, output = invoke('bad-path')
    assert result.returncode != 0 and not output.exists(), result.stderr
    replace(receipt, original)
    data = json.loads(original)
    data['final_time_s'] = 9.0
    replace(receipt, json.dumps(data).encode())
    result, output = invoke('bad-time')
    assert result.returncode != 0 and not output.exists(), result.stderr
    print('valid case linked; altered mask, frame, pressure, frame path, and timing rejected')
