#!/usr/bin/env python3
"""Compare saved nodal fields at common times in provisional P2 traces."""

import json
import sys
from pathlib import Path

import numpy as np


def load(path):
    meshes, frames = [], {}
    for line in Path(path).read_text().splitlines():
        if line.startswith('provisional mesh '):
            meshes.append(json.loads(line[len('provisional mesh '):]))
        elif line.startswith('provisional frame '):
            frame = json.loads(line[len('provisional frame '):])
            key = round(frame['time_s'] * 1e9)
            if key in frames or (frames and key <= max(frames)):
                raise ValueError('duplicate or unordered trace time')
            frames[key] = frame
    if len(meshes) != 1 or not frames:
        raise ValueError('missing mesh or trace frames')
    return meshes[0], frames


def audit(paths):
    inputs = [load(path) for path in paths]
    if len(inputs) < 2:
        raise ValueError('expected at least two traces')
    meta = inputs[0][0]
    for other, _ in inputs[1:]:
        for key in ('cells', 'cell_nodes', 'traction_faces', 'kinetic_pressure_faces',
                    'time_scheme', 'rho', 'mu',
                    'viscous_form', 'body_force'):
            if meta.get(key) != other.get(key):
                raise ValueError(f'incompatible trace metadata: {key}')
        baseline_correction = meta.get('divergence_correction', False)
        other_correction = other.get('divergence_correction', False)
        if not isinstance(baseline_correction, bool) or not isinstance(other_correction, bool):
            raise ValueError('invalid divergence_correction metadata')
        if baseline_correction != other_correction:
            raise ValueError('incompatible trace metadata: divergence_correction')
        if ([f['vertices'] for f in meta['boundary_faces']]
                != [f['vertices'] for f in other['boundary_faces']]):
            raise ValueError('incompatible boundary topology')
    times = sorted(set.intersection(*(set(frames) for _, frames in inputs)))
    if not times:
        raise ValueError('no shared times')
    rows = []
    for time in times:
        frames = [frames[time] for _, frames in inputs]
        row = {'time_s': time / 1e9}
        for key, unit in (('velocity_m_s', 'm_s'), ('pressure_pa', 'pa'),
                          ('vertices_m', 'm')):
            values = [np.asarray(frame[key], dtype=float) for frame in frames]
            if any(v.shape != values[0].shape or not np.isfinite(v).all() for v in values):
                raise ValueError(f'invalid field {key}')
            row[key + '_successive_max_abs_' + unit] = [
                float(np.max(np.abs(values[i] - values[i + 1])))
                for i in range(len(values) - 1)
            ]
        rows.append(row)
    return {'checks_passed': True, 'inputs': [Path(p).name for p in paths],
            'shared_times': len(times), 'rows': rows,
            'scope': 'Nodal differences between synthetic provisional traces on the same topology. Trace metadata do not encode every forcing or solver setting; verify matched run configurations separately. Differences are not exact errors or a convergence proof, and failed runs have no committed trajectory.'}


if __name__ == '__main__':
    result = audit(sys.argv[2:])
    Path(sys.argv[1]).write_text(json.dumps(result, indent=2, allow_nan=False) + '\n')
    print('compared', result['shared_times'], 'shared provisional field frames')
