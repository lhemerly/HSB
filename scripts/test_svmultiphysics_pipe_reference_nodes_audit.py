#!/usr/bin/env python3
"""Reject reference-node mapping and field corruptions."""
import argparse
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('source', type=Path)
    parser.add_argument('tetra', type=Path)
    parser.add_argument('mapping', type=Path)
    args = parser.parse_args()
    original = json.loads(args.mapping.read_text())
    auditor = Path(__file__).with_name('audit_svmultiphysics_pipe_reference_nodes.py')
    with tempfile.TemporaryDirectory(prefix='heart-reference-nodes-') as temporary:
        root = Path(temporary)
        for name in ('mapping', 'pressure', 'displacement', 'geometry', 'provenance', 'source_mesh_hash', 'converted_mesh_hash'):
            data = copy.deepcopy(original)
            if name == 'mapping': data['domains']['fluid']['reference_indices'][0] = data['domains']['solid']['reference_indices'][0]
            if name == 'pressure': data['domains']['fluid']['fields']['Pressure'][0] += 1
            if name == 'displacement': data['domains']['solid']['fields']['FS_Displacement'][0][0] += 1
            if name == 'geometry': data['domains']['fluid']['points'][0][0] += 1
            if name == 'provenance': data['reference_sha256'] = '0'*64
            if name == 'source_mesh_hash': data['domains']['fluid']['source_mesh_sha256'] = '0'*64
            if name == 'converted_mesh_hash': data['domains']['solid']['converted_mesh_sha256'] = '0'*64
            path = root/(name+'.json')
            path.write_text(json.dumps(data))
            result = subprocess.run([sys.executable,str(auditor),str(args.source),str(args.tetra),
                                     str(path),str(root/(name+'-audit.json'))],
                                    capture_output=True,check=False)
            if result.returncode == 0:
                raise RuntimeError(name + ' mutation was accepted')
            print(name + ' mutation rejected')


if __name__ == '__main__':
    main()
