#!/usr/bin/env python3
"""Compare Heart material output with pinned svMultiPhysics PK2 equations."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def upstream_first_piola(f, young, poisson):
    # Pinned read_mat_model derives these moduli and defaults Kpen to bulk.
    mu = 0.5 * young / (1 + poisson)
    bulk = young / (3 * (1 - 2 * poisson))
    c = f.T @ f
    j = np.linalg.det(f)
    if not np.isfinite(j) or j <= 0:
        raise ValueError('invalid deformation determinant')
    ci = np.linalg.inv(c)
    # compute_pk2cc projects S_bar = mu I; compute_svol_p selects M94.
    iso = mu * j**(-2/3) * (np.eye(3) - np.trace(c) * ci / 3)
    pressure = bulk * (1 - 1/j)
    second_piola = iso + pressure * j * ci
    return f @ second_piola


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('result', type=Path)
    parser.add_argument('new_audit', type=Path)
    args = parser.parse_args()
    raw = args.result.read_bytes()
    data = json.loads(raw)
    if (data.get('schema') != 'heart-svmultiphysics-material-parity-v1'
            or data.get('upstream_commit') != '100b5ac4ea54e501e7750efb669339c63963fc14'
            or data.get('young_modulus') != 1e7 or data.get('poisson_ratio') != 0.3
            or data.get('upstream_solver_executed') is not False):
        raise ValueError('unexpected material experiment metadata')
    c = 2**-0.5
    expected = {'identity': [[1,0,0],[0,1,0],[0,0,1]],
        'rotation': [[c,-c,0],[c,c,0],[0,0,1]], 'dilation': [[1.1,0,0],[0,1.1,0],[0,0,1.1]],
        'uniaxial': [[1.3,0,0],[0,1,0],[0,0,1]], 'shear': [[1,.4,0],[0,1,0],[0,0,1]],
        'compression': [[.8,0,0],[0,.9,0],[0,0,.95]],
        'mixed': [[1.12,.13,-.04],[.02,.94,.08],[.06,-.03,1.07]]}
    h = np.asarray([[.2,-.1,.05],[.03,-.15,.04],[.07,.02,.12]])
    cases = data['cases']
    if len(cases) != len(expected) or {case['name'] for case in cases} != set(expected):
        raise ValueError('unexpected deformation cases')
    checks = []
    for case in cases:
        f = np.asarray(case['deformation_gradient'], dtype=float)
        direction = np.asarray(case['direction'], dtype=float)
        stress = np.asarray(case['first_piola'], dtype=float)
        tangent = np.asarray(case['tangent_action'], dtype=float)
        if (f.shape != (3,3) or stress.shape != (3,3) or tangent.shape != (3,3)
                or direction.shape != (3,3) or not all(np.isfinite(x).all() for x in (f, direction, stress, tangent))
                or not np.allclose(f, expected[case['name']], rtol=0, atol=1e-15)
                or not np.array_equal(direction, h)):
            raise ValueError('malformed material case')
        j = float(np.linalg.det(f))
        if abs(j-case['jacobian']) > 1e-12:
            raise ValueError('Jacobian mismatch')
        reference = upstream_first_piola(f, 1e7, .3)
        epsilon = 1e-6
        derivative = (upstream_first_piola(f+epsilon*h,1e7,.3)-upstream_first_piola(f-epsilon*h,1e7,.3))/(2*epsilon)
        stress_error = float(np.max(np.abs(stress-reference)))
        tangent_error = float(np.max(np.abs(tangent-derivative)))
        stress_scale = float(max(1., np.max(np.abs(stress)), np.max(np.abs(reference))))
        tangent_scale = float(max(1., np.max(np.abs(tangent)), np.max(np.abs(derivative))))
        if stress_error > 1e-7 + 1e-12*stress_scale or tangent_error > 1e-6*tangent_scale:
            raise ValueError('material stress or tangent comparison failed')
        checks.append({'name':case['name'],'jacobian':j,'maximum_stress_error':stress_error,
            'relative_stress_error':stress_error/stress_scale,'maximum_tangent_error':tangent_error,
            'relative_tangent_error':tangent_error/tangent_scale})
    output = {'schema':'heart-svmultiphysics-material-parity-audit-v1',
        'result_sha256':hashlib.sha256(raw).hexdigest(),'checks_passed':True,'cases':checks,
        'upstream_commit':data['upstream_commit'],'upstream_solver_executed':False,
        'coupled_fsi_validated':False,'clinical_validation':False}
    with args.new_audit.open('x') as out:
        json.dump(output, out, indent=2, sort_keys=True, allow_nan=False)
        out.write('\n')


if __name__ == '__main__':
    main()
