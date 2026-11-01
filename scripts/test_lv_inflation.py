#!/usr/bin/env python3
"""Exercise actual inflation data, retained failure scoring and corrupted copies."""
import json
from pathlib import Path
import re
import shutil
import sys
import tempfile

from audit_lv_inflation import audit, native_residuals, sha, study


def rejects(fn):
    try:
        fn()
    except (AssertionError, ValueError, KeyError):
        return
    raise AssertionError('changed inflation evidence was accepted')


def rebind_input(root, name):
    path = root/'execution.json'
    record = json.loads(path.read_bytes())
    raw = (root/'case'/name).read_bytes()
    for item in record['effective_inputs']:
        if item['file'] == name:
            item.update(bytes=len(raw), sha256=sha(raw))
    path.write_text(json.dumps(record))


def main():
    roots = [Path(p).resolve() for p in sys.argv[1:4]]
    positive, _ = audit(roots[0])
    assert positive['default_startup_reference']['reproduction_passed']
    failed = study(roots)
    assert not failed['passed'] and not failed['metrics']['Velocity']['passed']
    log = (roots[0]/'solver.log').read_text().splitlines()
    index = max(i for i, row in enumerate(log) if re.match(r'^\s*ST\s', row))
    tokens = log[index].replace('[', ' [ ').replace(']', ' ] ').split()
    log[index] = f' ST {tokens[1]} {tokens[2]} [ {tokens[4]} 1.000e+00 1.000e+00 {tokens[7]}] [ {tokens[10]} {tokens[11]} {tokens[12]}]'
    rejects(lambda: native_residuals(('\n'.join(log)+'\n').encode(), 100, 5))
    with tempfile.TemporaryDirectory(prefix='heart-inflation-controls-') as temporary:
        root = Path(temporary)
        copy = root/'pressure-units'
        shutil.copytree(roots[0], copy)
        (copy/'case/endo_pressure.dat').write_text('2 1\n0 0\n1 1000\n')
        rebind_input(copy, 'endo_pressure.dat')
        rejects(lambda: audit(copy))
        copy = root/'material-units'
        shutil.copytree(roots[0], copy)
        p = copy/'case/solver.xml'
        text = p.read_text().replace('<Elasticity_modulus> 100000 </Elasticity_modulus>', '<Elasticity_modulus> 10000 </Elasticity_modulus>')
        assert text != p.read_text()
        p.write_text(text)
        rebind_input(copy, 'solver.xml')
        rejects(lambda: audit(copy))
        copy = root/'original-input'
        shutil.copytree(roots[0], copy)
        p = copy/'original-case/endo_pressure.dat'
        p.write_bytes(p.read_bytes()+b'\n')
        rejects(lambda: audit(copy))
        copy = root/'view-values'
        shutil.copytree(roots[0], copy)
        p = copy/'deformation.json'
        data = json.loads(p.read_bytes())
        data['frames'][10]['displacement_m'][0][0] += .001
        encoded = json.dumps(data, separators=(',', ':')).encode()
        p.write_bytes(encoded)
        p = copy/'index.html'
        html = p.read_bytes()
        start = html.index(b'<script type="application/json" id="data">')+len(b'<script type="application/json" id="data">')
        end = html.index(b'</script>', start)
        html = html[:start]+encoded+html[end:]
        p.write_bytes(html)
        p = copy/'execution.json'
        record = json.loads(p.read_bytes())
        record['presentation'].update(html_sha256=sha(html), deformation_json_sha256=sha(encoded))
        p.write_text(json.dumps(record))
        rejects(lambda: audit(copy))
    print('Actual default integrity/startup checks pass; temporal failure stays failed. Residual, Pa/CGS, original-input and hash-rebound displayed-value mutations reject. Original runs untouched.')


if __name__ == '__main__':
    main()
