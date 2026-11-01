#!/usr/bin/env python3
"""Exercise real native coupled data and corruption controls in private copies."""
import json
from pathlib import Path
import shutil
import sys
import tempfile

import numpy as np

from audit_lv_coupling import audit, circuit_check, compare, log_check, surface
from compare_svmultiphysics_upstream_run import sha
from test_svmultiphysics_lv import rewrite
from vtk_inline_reference import InlineVtk


def rejects(fn):
    try:
        fn()
    except (AssertionError, ValueError, KeyError):
        return
    raise AssertionError('corrupted coupled native evidence accepted')


def main():
    actual = Path(sys.argv[1]).resolve()
    result = audit(actual)
    assert result['passed']
    reference = (actual/'original-case/result_003.vtu').read_bytes()
    output = (actual/'case/1-procs/result_003.vtu').read_bytes()
    assert compare(reference, rewrite(output))['passed']
    for field in result['upstream_comparison']['fields']:
        def changed(a):
            a.flat[0] += 10
            return a
        assert not compare(reference, rewrite(output, field, changed))['passed']
    assert not compare(reference, rewrite(output, 'TimeValue', lambda a: np.full_like(a, .02)))['passed']
    readers = [InlineVtk((actual/f'case/1-procs/result_{i:03}.vtu').read_bytes()) for i in range(1, 4)]
    surf = surface((actual/'case/mesh/mesh-surfaces/endo.vtp').read_bytes())
    circuit = (actual/'case/1-procs/svZeroD_data').read_bytes()
    # Decimal/unit mistakes and a shifted time label must not pass the flux check.
    rejects(lambda: circuit_check(circuit.replace(b'9.99986', b'99.9986'), readers, surf))
    rejects(lambda: circuit_check(circuit.replace(b'14.3786', b'1437.86'), readers, surf))
    rejects(lambda: circuit_check(circuit.replace(b'0.02 ', b'0.03 '), readers, surf))
    log = (actual/'solver.log').read_bytes()
    log_check(log)
    rejects(lambda: log_check(log.replace(b'1.039e-10', b'1.039e-01').replace(b'1.040e-10', b'1.040e-01')))
    with tempfile.TemporaryDirectory(prefix='heart-coupling-controls-') as temporary:
        root = Path(temporary)
        for label, relative in [('library', 'case/libsvzero_interface.so'), ('0d-build', 'zero-d-build-record.json'),
                                ('input', 'case/solver.xml'), ('original', 'original-case/svzerod_3Dcoupling.json'),
                                ('raw-circuit', 'case/1-procs/svZeroD_data')]:
            copy = root/label
            shutil.copytree(actual, copy)
            path = copy/relative
            path.write_bytes(path.read_bytes()+b'\n')
            rejects(lambda: audit(copy))
        copy = root/'rebound-display'
        shutil.copytree(actual, copy)
        data_path = copy/'deformation.json'
        data = json.loads(data_path.read_bytes())
        data['frames'][0]['pressure_pa'] *= 10
        encoded = json.dumps(data, separators=(',', ':')).encode()
        data_path.write_bytes(encoded)
        html_path = copy/'index.html'
        html = html_path.read_bytes()
        start = html.index(b'<script type="application/json" id="data">')+len(b'<script type="application/json" id="data">')
        end = html.index(b'</script>', start)
        html = html[:start]+encoded+html[end:]
        html_path.write_bytes(html)
        receipt_path = copy/'execution.json'
        receipt = json.loads(receipt_path.read_bytes())
        receipt['presentation'].update(html_sha256=sha(html), deformation_json_sha256=sha(encoded))
        receipt_path.write_text(json.dumps(receipt))
        rejects(lambda: audit(copy))
    print('Actual native coupled run passes; all eight field mutations, time, unit, residual, provenance and hash-rebound display controls reject. Originals unchanged.')


if __name__ == '__main__':
    main()
