#!/usr/bin/env python3
"""Independently audit the moving-volume fixture with Gaussian quadrature."""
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
    command = ['cargo', 'run', '--quiet', '--release', '-p', 'hemo-geom', '--example', 'moving_volume_fixture']
    result = subprocess.run(command, check=True, text=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
    vertices, faces, summary = {}, [], None
    for line in result.stdout.splitlines():
        fields = line.split()
        if fields[0] == 'vertex' and len(fields) == 8:
            vertices[int(fields[1])] = np.array([float(x) for x in fields[2:]])
        elif fields[0] == 'face' and len(fields) == 7:
            faces.append((int(fields[1]), [int(x) for x in fields[2:5]], float(fields[5]), float(fields[6])))
        elif fields[0] == 'summary' and len(fields) == 7 and summary is None:
            summary = np.array([float(x) for x in fields[1:]])
        else:
            raise ValueError('unexpected fixture output')
    if sorted(vertices) != list(range(4)) or len(faces) != 4 or summary is None:
        raise ValueError('incomplete fixture output')
    records = np.array([vertices[i] for i in range(4)])
    original, endpoint = records[:, :3], records[:, 3:]
    expected_original = np.array([[0.,0.,0.], [1.,0.,0.], [0.,1.,0.], [0.,0.,1.]])
    displacement = np.array([[.01,-.02,.03], [.2,-.05,.1], [.07,.1,-.05], [-.04,.03,.15]])
    if not np.array_equal(original, expected_original) or np.max(np.abs(endpoint-original-displacement)) > 1e-15:
        raise ValueError('fixture inputs do not match independent reference')
    duration, old_volume, new_volume, total, residual, reported_min = summary
    if duration != .8 or not 0. < reported_min <= 1.:
        raise ValueError('fixture summary out of range')
    volume = lambda v: float(np.linalg.det((v[1:]-v[0]).T)/6.)
    old_ref, new_ref = volume(original), volume(endpoint)
    # Four-point Gauss-Legendre in time, independently of production Simpson.
    abscissa, weights = np.polynomial.legendre.leggauss(4)
    times, weights = (abscissa+1.)/2., weights/2.
    errors, swept = [], []
    keys = set()
    for face_id, ids, observed, flux in faces:
        if face_id in keys or len(set(ids)) != 3 or any(i not in range(4) for i in ids):
            raise ValueError('invalid face identity')
        keys.add(face_id)
        remaining = next(iter(set(range(4))-set(ids)))
        p = original[ids]; d = (endpoint-original)[ids]
        normal = np.cross(p[1]-p[0], p[2]-p[0])
        if np.dot(normal, original[remaining]-p.mean(axis=0)) >= 0.:
            raise ValueError('face normal is not outward')
        value = 0.
        for t, weight in zip(times, weights, strict=True):
            q = p+t*d
            value += weight*np.dot(np.mean(d, axis=0), np.cross(q[1]-q[0],q[2]-q[0]))/2.
        errors += [abs(value-observed), abs(flux-observed/duration)]
        swept.append(value)
    errors.extend([abs(old_volume-old_ref),abs(new_volume-new_ref),abs(total-sum(swept)),
                   abs(residual-(sum(swept)-(new_ref-old_ref)))])
    maximum = float(max(errors))
    report = {'schema':'hemo-moving-volume-independent-audit-v1','command':command,
              'fixture_stdout_sha256':hashlib.sha256(result.stdout.encode()).hexdigest(),
              'audit_script_sha256':sha(__file__), 'fixture_source_sha256':sha('crates/hemo-geom/examples/moving_volume_fixture.rs'),
              'maximum_absolute_error':maximum, 'absolute_tolerance':1e-13,
              'face_swept_volume_m3':swept,'independent_initial_volume_m3':old_ref,
              'independent_endpoint_volume_m3':new_ref,'passed':maximum<=1e-13,
              'scope':'prescribed linear motion of one synthetic tetrahedron'}
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if report['passed'] else 1


if __name__ == '__main__':
    raise SystemExit(main())
