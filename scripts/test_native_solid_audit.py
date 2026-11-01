#!/usr/bin/env python3
"""Check the independent audit against retained native data and corrupted copies."""
import base64
import json
from pathlib import Path
import shutil
import struct
import sys
import tempfile
import xml.etree.ElementTree as ET
import zlib

from audit_native_solid_patch import audit, sha
from vtk_inline_reference import InlineVtk
from vtk_stream_reference import TYPES


def main():
    suite = Path(sys.argv[1]).resolve()
    actual = suite/'coarse-run'
    analytical = suite/'coarse-case'/'analytical.json'
    assert audit(actual, analytical)['passed']
    with tempfile.TemporaryDirectory(prefix='heart-native-solid-audit-') as temporary:
        root = Path(temporary)
        for name, relative in [('report', 'index.html'), ('source', 'source.vtu'), ('native-input', 'native/solver.xml')]:
            copy = root/name
            shutil.copytree(actual, copy)
            path = copy/relative
            path.write_bytes(path.read_bytes()+b'\n')
            try:
                audit(copy, analytical)
            except (AssertionError, ValueError):
                pass
            else:
                raise AssertionError(f'{name} corruption was accepted')
        # Rewrite every data array to a supported inline encoding, reversing
        # displacement only. Rebind the byte hash in the copied execution record
        # so the numerical check, rather than the hash gate, must reject it.
        copy = root/'wrong-displacement'
        shutil.copytree(actual, copy)
        path = copy/'native/1-procs/result_001.vtu'
        reader = InlineVtk(path.read_bytes())
        for node in reader.root.iter('DataArray'):
            values = reader.array_node(node)
            if node.get('Name') == 'Displacement':
                values = -values
            raw = values.astype(TYPES[node.get('type')]).tobytes()
            compressed = zlib.compress(raw)
            header = struct.pack('<IIII', 1, len(raw), len(raw), len(compressed))
            node.text = (base64.b64encode(header)+base64.b64encode(compressed)).decode()
            node.set('format', 'binary')
            node.attrib.pop('offset', None)
        for node in reader.root.findall('AppendedData'):
            reader.root.remove(node)
        raw = ET.tostring(reader.root)
        path.write_bytes(raw)
        record = json.loads((copy/'execution.json').read_text())
        record['results'][0].update(sha256=sha(raw), bytes=len(raw))
        (copy/'execution.json').write_text(json.dumps(record))
        result = audit(copy, analytical)
        assert not result['passed']
        assert not result['results'][0]['checks']['displacement_max_m']
        assert not result['results'][0]['checks']['reconstructed_stress_max_pa']
        assert not result['results'][0]['checks']['free_force_residual_max_n']
    print('Actual native pass; changed report, mesh and native input reject; hash-rebound wrong displacement fails numerical gates. Originals unchanged.')


if __name__ == '__main__':
    main()
