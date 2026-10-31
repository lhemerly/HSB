#!/usr/bin/env python3
"""Independent exact element-pattern count for the converted pipe P2/P1 space."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('fluid', type=Path)
    parser.add_argument('new_report', type=Path)
    args = parser.parse_args()
    points, cells = read_output(args.fluid)
    cells = cells.astype(np.uint64)
    vertices = len(points)
    edges = np.stack([np.sort(cells[:, [i, j]], axis=1) for i, j in
                      ((0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3))], axis=1)
    encoded = edges[:, :, 0] * vertices + edges[:, :, 1]
    unique, inverse = np.unique(encoded, return_inverse=True)
    p2 = np.column_stack((cells, inverse.reshape(-1, 6) + vertices)).astype(np.uint64)
    velocity_nodes = vertices + len(unique)
    vv = int(np.unique((p2[:, :, None] * velocity_nodes + p2[:, None, :]).ravel()).size)
    vp = int(np.unique((p2[:, :, None] * vertices + cells[:, None, :]).ravel()).size)
    pp = int(np.unique((cells[:, :, None] * vertices + cells[:, None, :]).ravel()).size)
    report = {'schema': 'heart-svmultiphysics-pipe-p2-pattern-v1',
              'fluid_sha256': hashlib.sha256(args.fluid.read_bytes()).hexdigest(),
              'vertices': vertices, 'tetrahedra': len(cells), 'edges': len(unique),
              'velocity_nodes': velocity_nodes, 'velocity_velocity_pairs': vv,
              'velocity_pressure_pairs': vp, 'pressure_pressure_pairs': pp,
              'full_element_pattern_nonzeros': 9 * vv + 6 * vp + pp,
              'scientific_acceptance': False}
    with args.new_report.open('x') as out:
        json.dump(report, out, indent=2, sort_keys=True)
        out.write('\n')


if __name__ == '__main__':
    main()
