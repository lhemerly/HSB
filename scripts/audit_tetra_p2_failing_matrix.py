#!/usr/bin/env python3
"""Independently check a captured, row-scaled tetra sparse linear system."""
import json
import math
import sys
from pathlib import Path

import numpy as np


def audit(path):
    with path.open(encoding='ascii') as stream:
        n, nnz = map(int, next(stream).split())
        if not 1 <= n <= 512 or not n <= nnz <= n*n:
            raise ValueError('invalid bounded matrix dimensions')
        matrix = np.zeros((n, n))
        seen = set()
        for _ in range(nnz):
            row, col, value = next(stream).split()
            row, col, value = int(row), int(col), float(value)
            if not (0 <= row < n and 0 <= col < n) or not math.isfinite(value) or (row, col) in seen:
                raise ValueError('invalid matrix entry')
            seen.add((row, col))
            matrix[row, col] = value
        if next(stream).strip() != 'B':
            raise ValueError('missing right-hand side')
        rhs = np.array([float(next(stream)) for _ in range(n)])
        if next(stream).strip() != 'X':
            raise ValueError('missing iterative solution')
        iterative = np.array([float(next(stream)) for _ in range(n)])
        if stream.read().strip() or not np.isfinite(rhs).all() or not np.isfinite(iterative).all():
            raise ValueError('invalid vector data')
    rhs_norm = np.linalg.norm(rhs)
    if not math.isfinite(rhs_norm) or rhs_norm == 0:
        raise ValueError('invalid right-hand side norm')
    direct = np.linalg.solve(matrix, rhs)
    singular = np.linalg.svd(matrix, compute_uv=False)
    if not np.isfinite(direct).all() or singular[-1] <= 0:
        raise ValueError('singular or non-finite direct solution')
    residual = np.linalg.norm(matrix @ direct - rhs)
    relative = residual / rhs_norm
    if not math.isfinite(relative) or relative > 1e-11:
        raise ValueError('independent direct residual exceeds tolerance')
    return {
        'dimension': n, 'stored_entries': nnz,
        'singular_min': float(singular[-1]), 'singular_max': float(singular[0]),
        'condition_2': float(singular[0] / singular[-1]),
        'iterative_relative_residual': float(np.linalg.norm(matrix @ iterative - rhs) / rhs_norm),
        'direct_relative_residual': float(relative),
        'direct_backward_error': float(residual / (np.linalg.norm(matrix) * np.linalg.norm(direct) + rhs_norm)),
        'direct_solution_norm': float(np.linalg.norm(direct)),
        'iterative_solution_norm': float(np.linalg.norm(iterative)),
        'scope': 'captured synthetic row-scaled linear system; not a nonlinear or full-cycle validation',
        'checks_passed': True,
    }


if __name__ == '__main__':
    source, output = map(Path, sys.argv[1:3])
    result = audit(source)
    with output.open('x', encoding='utf-8') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps(result, allow_nan=False))
