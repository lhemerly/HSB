#!/usr/bin/env python3
"""Positive native bindings plus corruption/value mutations in private copies."""
import json
from pathlib import Path
import shutil
import sys
import tempfile

from compare_svmultiphysics_lv import audit_presentation, native_build_context, sha


def context(root):
    raw = (root/'case/1-procs/result_005.vtu').read_bytes()
    return native_build_context(root/'execution.json', raw, case_manifest_filename='svmultiphysics-lv-reference.json',
                                run_schema='heart-svmultiphysics-lv-cli-v1')


def rejected(fn):
    try:
        fn()
    except (AssertionError, ValueError, KeyError):
        return
    raise AssertionError('changed native context unexpectedly accepted')


def main():
    actual = Path(sys.argv[1]).resolve()
    context(actual)
    audit_presentation(actual/'execution.json')
    with tempfile.TemporaryDirectory(prefix='heart-lv-context-') as temporary:
        root = Path(temporary)
        for name, relative in [('build', 'build-record.json'), ('log', 'solver.log'),
                               ('input', 'case/solver.xml'), ('output', 'case/1-procs/result_005.vtu')]:
            copy = root/name
            shutil.copytree(actual, copy)
            p = copy/relative
            p.write_bytes(p.read_bytes()+b'\n')
            rejected(lambda: context(copy))
        copy = root/'binary-id'
        shutil.copytree(actual, copy)
        p = copy/'execution.json'
        value = json.loads(p.read_bytes())
        value['solver_sha256'] = '0'*64
        p.write_text(json.dumps(value))
        rejected(lambda: context(copy))
        copy = root/'view-values'
        shutil.copytree(actual, copy)
        p = copy/'deformation.json'
        original = p.read_bytes()
        data = json.loads(original)
        data['frames'][0]['displacement_m'][0][0] += 1e-5
        encoded = json.dumps(data, separators=(',', ':')).encode()
        p.write_bytes(encoded)
        html_path = copy/'index.html'
        html = html_path.read_bytes()
        start = html.index(b'<script type="application/json" id="data">')+len(b'<script type="application/json" id="data">')
        end = html.index(b'</script>', start)
        html = html[:start]+encoded+html[end:]
        html_path.write_bytes(html)
        receipt = json.loads((copy/'execution.json').read_bytes())
        receipt['presentation'].update(deformation_json_sha256=sha(encoded), html_sha256=sha(html))
        (copy/'execution.json').write_text(json.dumps(receipt))
        rejected(lambda: audit_presentation(copy/'execution.json'))
    print('Native/build/input/output/log identities verified; all five corruptions reject. Hash-rebound changed displayed displacement also rejects. Originals untouched.')


if __name__ == '__main__':
    main()
