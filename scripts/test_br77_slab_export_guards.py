#!/usr/bin/env python3
"""Exercise artifact-audit guards against controlled corruptions of a slab."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET

source = Path(sys.argv[1])
checker = Path(__file__).with_name('check_br77_slab_export.py')

def check(path, expected_success):
    result = subprocess.run([sys.executable, str(checker), str(path)], capture_output=True, text=True)
    if (result.returncode == 0) != expected_success:
        raise SystemExit(f'unexpected audit result: {result.stdout} {result.stderr}')

check(source, True)
with tempfile.TemporaryDirectory(prefix='heart-br77-guards-') as tmp:
    root = Path(tmp)
    for mutation in ('label', 'connectivity', 'legacy_header'):
        dest = root / mutation
        shutil.copytree(source, dest)
        if mutation == 'legacy_header':
            path = dest/'slab.vtk'
            path.write_text(path.read_text().replace('ASCII\n', 'BINARY\n', 1))
        else:
            xml = dest/'slab.vtu'
            tree = ET.parse(xml)
            section, name = ('CellData','stim_region') if mutation == 'label' else ('Cells','offsets')
            node = tree.find(f'./UnstructuredGrid/Piece/{section}/DataArray[@Name="{name}"]')
            values = node.text.split()
            values[0] = '2' if mutation == 'label' else '5'
            node.text = ' '.join(values)
            tree.write(xml, encoding='unicode', xml_declaration=True)
            if mutation == 'label':
                legacy = dest/'slab.vtk'
                head, data = legacy.read_text().split('LOOKUP_TABLE default\n', 1)
                labels = data.split()
                labels[0] = '2'
                legacy.write_text(head+'LOOKUP_TABLE default\n'+'\n'.join(labels)+'\n')
        check(dest, False)
print('baseline accepted; changed label, connectivity and legacy header rejected')
