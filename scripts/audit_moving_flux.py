#!/usr/bin/env python3
"""Independent per-face and per-cell audit of the moving-flux fixture."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    command = ['cargo', 'run', '--quiet', '--release', '-p', 'hemo-fields', '--example', 'moving_flux_fixture']
    process = subprocess.run(command, check=True, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    fixture = json.loads(process.stdout)
    points = np.asarray(fixture['points'], dtype=float)
    if points.shape != (8, 2, 3) or len(fixture['cells']) != 6 or len(fixture['faces']) != 18:
        raise ValueError('unexpected fixture shape')
    original, endpoint = points[:, 0, :], points[:, 1, :]
    expected = np.array([[x, y, z] for z in range(2) for y in range(2) for x in range(2)], dtype=float)
    if not np.array_equal(original, expected):
        raise ValueError('unexpected source coordinates')
    x, y, z = original.T
    requested = np.column_stack((.04*x+.01*y*z, -.03*y+.01*x*z, .02*z+.01*x*y))
    if np.max(np.abs(endpoint-original-requested)) > 1e-15:
        raise ValueError('unexpected displacement')
    cells = [tuple(c['vertices']) for c in fixture['cells']]
    incidence = {}
    for i, cell in enumerate(cells):
        if len(set(cell)) != 4 or any(v not in range(8) for v in cell):
            raise ValueError('invalid cell')
        for omitted in range(4):
            face = tuple(sorted(v for j, v in enumerate(cell) if j != omitted))
            incidence.setdefault(face, []).append(i)
    if len(incidence) != 18 or any(len(x) not in (1, 2) for x in incidence.values()):
        raise ValueError('invalid independent incidence')
    gauss, weights = np.polynomial.legendre.leggauss(4)
    times, weights = (gauss+1.)/2., weights/2.
    cell_sum, boundary_total, seen, errors = np.zeros(6), 0., set(), []
    for face in fixture['faces']:
        ids = tuple(face['vertices'])
        if ids not in incidence or ids in seen:
            raise ValueError('face identity mismatch')
        seen.add(ids)
        owners = incidence[ids]
        owner = face['owner']
        if owner != min(owners) or face['neighbour'] != (max(owners) if len(owners) == 2 else None):
            raise ValueError('owner or neighbour mismatch')
        if (face['boundary'] is None) != (len(owners) == 2):
            raise ValueError('boundary identity mismatch')
        opposite = next(iter(set(cells[owner])-set(ids)))
        p, d = original[list(ids)], (endpoint-original)[list(ids)]
        sign = -1. if np.dot(np.cross(p[1]-p[0], p[2]-p[0]), original[opposite]-p[0]) > 0. else 1.
        integral = 0.
        for t, weight in zip(times, weights, strict=True):
            q = p+t*d
            integral += weight*sign*np.dot(d.mean(axis=0), np.cross(q[1]-q[0],q[2]-q[0]))/2.
        errors.extend((abs(face['swept']-integral), abs(face['scalar_amount']+3.25*integral)))
        cell_sum[owner] += integral
        if len(owners) == 2:
            cell_sum[face['neighbour']] -= integral
        else:
            boundary_total += -3.25*integral
    volume = lambda vertices: abs(float(np.linalg.det((vertices[1:]-vertices[0]).T)))/6.
    old_total, new_total = 0., 0.
    for i, record in enumerate(fixture['cells']):
        old, new = volume(original[list(cells[i])]), volume(endpoint[list(cells[i])])
        errors.extend((abs(record['old_volume']-old), abs(record['new_volume']-new),
                       abs(record['swept_sum']-cell_sum[i]), abs(cell_sum[i]-(new-old)),
                       abs(record['residual']-(cell_sum[i]-(new-old))), abs(record['scalar']-3.25)))
        old_total += 3.25*old
        new_total += 3.25*new
    errors.extend((abs(fixture['old_total']-old_total), abs(fixture['new_total']-new_total),
                   abs(fixture['boundary']-boundary_total), abs(new_total-old_total+boundary_total)))
    maximum = float(max(errors))
    report = {'schema':'hemo-moving-flux-independent-audit-v1','command':command,
              'fixture_stdout_sha256':hashlib.sha256(process.stdout.encode()).hexdigest(),
              'audit_script_sha256':sha(__file__), 'fixture_source_sha256':sha('crates/hemo-fields/examples/moving_flux_fixture.rs'),
              'cells':6,'faces':18,'internal_faces':sum(len(v)==2 for v in incidence.values()),
              'maximum_absolute_error':maximum,'absolute_tolerance':1e-12,'passed':maximum<=1e-12,
              'scope':'six synthetic cells, prescribed motion, zero physical flux and uniform passive scalar'}
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if report['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
