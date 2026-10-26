#!/usr/bin/env python3
"""Independent NumPy geometry, divergence and quadratic-optimality validation.

Small cases also use a dense direct solve. Full-volume checks certify primal
feasibility and KKT stationarity, not a second iterative solve or fluid physics.
"""
import argparse
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy import sparse


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def validate(directory):
    record = json.loads((directory / 'result.json').read_text())
    checks = []
    def same(name, actual, expected, rtol=3e-12, atol=1e-25):
        assert (np.array_equal(actual, expected) if rtol == 0 and atol == 0
                else np.allclose(actual, expected, rtol=rtol, atol=atol)), name
        checks.append(name)
    def load(name, dtype='<f8', width=None):
        value = np.fromfile(directory / name, dtype=dtype)
        return value if width is None else value.reshape(-1, width)
    p = load('positions.f64', width=3)
    t = load('cells.u32', '<u4', 4)
    u = load('velocity.f64', width=3)
    bc = load('boundary.f64')
    provenance = {}
    if record['input']['kind'] == 'imported_reference':
        # This acceptance workflow is explicitly the frozen public coronary
        # case. Research examples themselves accept other labelled VTU inputs.
        reference = Path('data/vtu-reference-validation/reference')
        mesh = np.load(reference / 'mesh.npz', allow_pickle=False)
        fields = np.load(reference / 'fields.npz', allow_pickle=False)
        same('frozen source point order and declared scale', p, mesh['positions'] * record['input']['metres_per_source_unit'], 0, 0)
        same('frozen source cell order', t, mesh['cells'], 0, 0)
        same('frozen source velocity and declared scale', u, fields[record['input']['velocity_array']] * record['input']['velocity_to_m_s'], 0, 0)
        provenance = {str(reference / f): sha(reference / f) for f in ['mesh.npz', 'fields.npz', 'reference.json']}
    raw_faces = np.concatenate([t[:, [j for j in range(4) if i != j]] for i in range(4)])
    owners = np.tile(np.arange(len(t)), 4)
    opposite = np.concatenate([t[:, i] for i in range(4)])
    raw_faces.sort(axis=1)
    faces, inverse, counts = np.unique(raw_faces, axis=0, return_inverse=True, return_counts=True)
    assert np.all((counts == 1) | (counts == 2))
    owner = np.full(len(faces), len(t), dtype=np.int64)
    neighbour = np.full(len(faces), -1, dtype=np.int64)
    np.minimum.at(owner, inverse, owners)
    np.maximum.at(neighbour, inverse, owners)
    exterior = counts == 1
    neighbour[exterior] = -1
    owner_opposite = np.zeros(len(faces), dtype=np.int64)
    mask = owners == owner[inverse]
    owner_opposite[inverse[mask]] = opposite[mask]
    same('face vertices', load('face-vertices.u32', '<u4', 3), faces, 0, 0)
    indices = load('face-indices.i32', '<i4', 3)
    bi = np.full(len(faces), -1); bi[exterior] = np.arange(exterior.sum())
    same('owner neighbour boundary identity', indices, np.column_stack((owner, neighbour, bi)), 0, 0)
    av = np.cross(p[faces[:, 1]] - p[faces[:, 0]], p[faces[:, 2]] - p[faces[:, 0]]) / 2
    flip = np.einsum('ij,ij->i', av, p[owner_opposite] - p[faces[:, 0]]) > 0
    av[flip] *= -1
    area = np.linalg.norm(av, axis=1)
    normal = av / area[:, None]
    edges = p[t[:, 1:]] - p[t[:, :1]]
    volume = np.abs(np.linalg.det(edges)) / 6
    adjacent_volume = volume[owner].copy()
    adjacent_volume[~exterior] += volume[neighbour[~exterior]]
    weight = 4 * area**2 / (3 * adjacent_volume)
    same('face geometry and weights', load('face-geometry.f64', width=5), np.column_stack((area, weight, normal)), atol=2e-14)
    fixed = exterior.copy(); fixed[exterior] = np.isfinite(bc)
    free = ~fixed
    raw = np.einsum('ij,ij->i', u[faces].mean(axis=1), av)
    q0 = raw.copy(); q0[fixed] = bc[np.isfinite(bc)]
    initial = load('initial.f64'); corrected = load('corrected.f64'); potential = load('potential.f64')
    same('initial integrated nodal flux and prescriptions', initial, q0, atol=1e-20)
    same('prescribed boundary bit preservation', corrected[fixed].view('u8'), bc[np.isfinite(bc)].view('u8'), 0, 0)
    rows = np.concatenate((owner, neighbour[~exterior]))
    cols = np.concatenate((np.arange(len(faces)), np.flatnonzero(~exterior)))
    data = np.concatenate((np.ones(len(faces)), -np.ones((~exterior).sum())))
    incidence = sparse.csr_matrix((data, (rows, cols)), shape=(len(t), len(faces)))
    balance = incidence @ corrected
    same('cell balance', load('balance.f64'), balance, atol=1e-20)
    tolerance = record['balance_tolerance_m3_s']
    assert np.max(np.abs(balance)) <= tolerance
    checks.append('all original cell conservation equations')
    delta = weight[free] * (incidence[:, free].T @ potential)
    # Primal feasibility plus stationarity certifies the unique minimizer in
    # face-flow space, including closed-component pressure-gauge nullspaces.
    same('KKT stationarity every adjustable face', corrected[free] - initial[free], delta, rtol=2e-8, atol=2e-20)
    objective = np.sum((corrected[free] - initial[free])**2 / weight[free])
    same('weighted correction objective', objective, record['weighted_correction_squared_m5_s2'], atol=1e-25)
    if len(t) <= 1000:
        bf = incidence[:, free].toarray()
        matrix = (bf * weight[free]) @ bf.T
        rhs = -(incidence @ initial)
        if record['closed_components']:
            assert record['components'] == 1
            x = np.zeros(len(t)); x[1:] = np.linalg.solve(matrix[1:, 1:], rhs[1:])
        else:
            x = np.linalg.solve(matrix, rhs)
        expected = initial.copy(); expected[free] += weight[free] * (bf.T @ x)
        same('independent dense minimizer', corrected, expected, rtol=2e-8, atol=2*tolerance)
    return {'directory': str(directory), 'checks': checks, 'check_count': len(checks),
            'points': len(p), 'cells': len(t), 'faces': len(faces),
            'maximum_balance_m3_s': float(np.max(np.abs(balance))),
            'relative_flux_correction_l2': float(np.linalg.norm(corrected-initial)/max(np.linalg.norm(initial), np.finfo(float).tiny)),
            'reference_sha256': provenance,
            'inputs_sha256': {f.name: sha(f) for f in sorted(directory.iterdir()) if f.is_file()}}


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('output', type=Path)
    parser.add_argument('directories', nargs='+', type=Path)
    args = parser.parse_args()
    assert not args.output.exists()
    cases = [validate(p) for p in args.directories]
    result = {'schema': 'hemo-conservative-flux-independent-v1', 'cases': cases,
              'checks': sum(c['check_count'] for c in cases), 'script_sha256': sha(__file__),
              'scientific_acceptance': False, 'full_coupling_complete': False}
    args.output.write_text(json.dumps(result, indent=2)+'\n')
    print(json.dumps({'checks': result['checks'], 'cases': [{k:v for k,v in c.items() if k not in ['inputs_sha256','checks']} for c in cases]}), flush=True)
