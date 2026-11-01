#!/usr/bin/env python3
"""Check real native filling and reject corrupted physical/report evidence."""
import json
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np

from audit_lv_filling import audit
from compare_svmultiphysics_upstream_run import sha
from test_svmultiphysics_lv import rewrite


def rejects(fn):
    try:
        fn()
    except (AssertionError, ValueError, KeyError):
        return
    raise AssertionError('changed native filling evidence accepted')


def main():
    actual = Path(sys.argv[1]).resolve()
    checked, _ = audit(actual)
    assert checked['passed']
    study_root = actual.parent
    temporal = json.loads((study_root/'temporal.json').read_text())
    assert not temporal['passed'] and not temporal['metrics']['Velocity']['passed']
    assert all(m['passed'] for name, m in temporal['metrics'].items() if name != 'Velocity')
    default_increase = checked['volume_balance']['mesh_volume_increase_m3']
    for label in ('lower-pressure', 'higher-resistance'):
        control, _ = audit(study_root/label)
        assert control['passed'] and 0 < control['volume_balance']['mesh_volume_increase_m3'] < default_increase
    with tempfile.TemporaryDirectory(prefix='heart-filling-controls-') as temporary:
        root = Path(temporary)
        for label, relative in [('library', 'case/libsvzero_interface.so'), ('original', 'original-case/solver.xml')]:
            copy = root/label
            shutil.copytree(actual, copy)
            p = copy/relative
            p.write_bytes(p.read_bytes()+b'\n')
            rejects(lambda: audit(copy))
        # Step 1 is outside the twenty displayed frames: the independent audit
        # must still catch a finite but wrongly scaled native velocity there.
        for label, field, transform in [
            ('native-velocity', 'Velocity', lambda x: x*100),
            ('native-time', 'TimeValue', lambda x: np.full_like(x, .02))]:
            copy = root/label
            shutil.copytree(actual, copy)
            p = copy/'case/1-procs/result_001.vtu'
            p.write_bytes(rewrite(p.read_bytes(), field, transform))
            rejects(lambda: audit(copy))
        copy = root/'rebound-display'
        shutil.copytree(actual, copy)
        p = copy/'deformation.json'
        data = json.loads(p.read_bytes())
        data['frames'][0]['displacement_m'][0][0] += 1e-5
        encoded = json.dumps(data, separators=(',', ':')).encode()
        p.write_bytes(encoded)
        h = copy/'index.html'
        html = h.read_bytes()
        start = html.index(b'<script type="application/json" id="data">')+len(b'<script type="application/json" id="data">')
        end = html.index(b'</script>', start)
        html = html[:start]+encoded+html[end:]
        h.write_bytes(html)
        p = copy/'execution.json'
        record = json.loads(p.read_bytes())
        record['presentation'].update(html_sha256=sha(html), deformation_json_sha256=sha(encoded))
        p.write_text(json.dumps(record))
        rejects(lambda: audit(copy))
    print('Actual filling/volume/interface checks and two parameter controls pass; velocity temporal failure remains failed. Library, original input, non-displayed native velocity/time and hash-rebound display mutations reject; originals unchanged.')


if __name__ == '__main__':
    main()
