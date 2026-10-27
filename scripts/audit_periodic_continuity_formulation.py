#!/usr/bin/env python3
"""Check saved formulation evidence and the exact planned residual normalization."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import check_periodic_continuity_initializer as f


def sha(path):
    with open(path, 'rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main(input_path, output_path):
    saved = json.loads(input_path.read_text())
    issues = []
    if saved['plan_sha256'] != sha(f.PLAN) or saved['script_sha256'] != sha(Path(f.__file__)):
        issues.append('formulation source or plan hash mismatch')
    rows = []
    for case in saved['cases']:
        n, kind = case['n'], case['field']
        grid = f.Periodic(n)
        u = f.fields(n, kind)
        jac = grid.jacobian(u)
        p, _ = grid.pressure(u)
        a = (-np.einsum('...j,...ij->...i', u, jac) - grid.gradient(p)/f.RHO
             + f.NU*np.stack([grid.laplacian(u[..., i]) for i in range(3)], axis=-1))
        pt = grid.poisson(-2*f.RHO*np.einsum('...ij,...ji->...', jac, grid.jacobian(a)))
        h = f.L/n
        cs2 = (h/(.05/case['steps']))**2/3
        rho = 1+p/(f.RHO*cs2)
        rt = pt/(f.RHO*cs2)
        adv = grid.divergence(rho[..., None]*u)
        delta = grid.gradient(grid.poisson(-rt-adv))/rho[..., None]
        residual = rt + grid.divergence(rho[..., None]*(u+delta))
        denominator = np.linalg.norm(np.abs(rt)+np.abs(adv))
        ratio = float(np.linalg.norm(residual)/denominator)
        if not np.isfinite(ratio) or ratio > 1e-10:
            issues.append(f'planned continuity residual {kind} {n}')
        rows.append({'field': kind, 'n': n, 'planned_continuity_relative_residual': ratio})
    if len(rows)!=6 or not saved['passed']:
        issues.append('missing or failed formulation cases')
    report = {'schema': 'periodic-continuity-formulation-audit-v1', 'passed': not issues,
              'issues': issues, 'results_sha256': sha(input_path), 'audit_script_sha256': sha(Path(__file__)),
              'cases': rows, 'independent_solver_acceptance': False}
    with output_path.open('x') as out:
        json.dump(report, out, indent=2, allow_nan=False)
        out.write('\n')
    print(json.dumps({'passed': report['passed'], 'issues': issues}))
    return report['passed']


if __name__ == '__main__':
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input', type=Path, required=True)
    p.add_argument('--output', type=Path, required=True)
    args = p.parse_args()
    raise SystemExit(0 if main(args.input, args.output) else 2)
