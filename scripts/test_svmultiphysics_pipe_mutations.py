#!/usr/bin/env python3
"""Exercise rejection of altered prepared pipe geometry and interface tags."""
import argparse
import json
from pathlib import Path
import shutil
import subprocess
import tempfile
import xml.etree.ElementTree as ET


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('case_root', type=Path)
    parser.add_argument('prepared_directory', type=Path)
    parser.add_argument('native_interface_executable', type=Path)
    args = parser.parse_args()
    files = [domain + suffix for domain in ('fluid', 'solid')
             for suffix in ('.vtu', '-parents.json', '-boundary-tags.json')]
    for mutation in ('duplicate_vertex', 'flipped_boundary', 'duplicate_interface'):
        with tempfile.TemporaryDirectory(prefix='heart-pipe-mutation-') as temp:
            out = Path(temp) / 'prepared'
            out.mkdir()
            for name in files:
                shutil.copyfile(args.prepared_directory / name, out / name)
            if mutation == 'duplicate_vertex':
                path = out / 'fluid.vtu'
                tree = ET.parse(path)
                node = next(n for n in tree.findall('./UnstructuredGrid/Piece/Cells/DataArray')
                            if n.get('Name') == 'connectivity')
                items = node.text.split()
                items[1] = items[0]
                node.text = ' '.join(items)
                tree.write(path, encoding='unicode')
            else:
                path = out / 'fluid-boundary-tags.json'
                tags = json.loads(path.read_text())
                if mutation == 'flipped_boundary':
                    tags['start'][0][1:] = reversed(tags['start'][0][1:])
                else:
                    tags['interface'][1] = tags['interface'][0]
                path.write_text(json.dumps(tags))
            if mutation == 'duplicate_interface':
                command = [str(args.native_interface_executable), str(out / 'fluid.vtu'),
                           str(out / 'fluid-boundary-tags.json'), str(out / 'solid.vtu'),
                           str(out / 'solid-boundary-tags.json'), str(Path(temp) / 'report.json')]
                expected = 'duplicate interface face'
            else:
                command = ['python3', 'scripts/audit_svmultiphysics_pipe_tetra.py',
                           str(args.case_root), str(out), str(Path(temp) / 'report.json')]
                expected = 'nonpositive tetrahedron' if mutation == 'duplicate_vertex' else 'orientation not outward'
            result = subprocess.run(command, capture_output=True, text=True, check=False)
            if result.returncode == 0 or expected not in result.stderr:
                raise RuntimeError(f'{mutation} was not rejected as expected: {result.stderr}')
            print(mutation, 'rejected')


if __name__ == '__main__':
    main()
