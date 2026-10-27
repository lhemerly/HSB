#!/usr/bin/env python3
"""Plane sections of admitted triangular boundaries; no subdomain is created."""
import argparse
import hashlib
import json
import re
import resource
import time
import zipfile
from pathlib import Path

import numpy as np

ROOT = Path('data/coronary-healthy-validation/prepared-v5')
ZIP = Path('data/coronary-healthy-validation/assets/0066_H_CORO_H.zip')
ACQUISITION = Path('data/coronary-healthy-validation/assets/acquisition.json')
PLAN = Path('docs/coronary-cut-section-preflight-plan.md')
CUTS = [('LAD', 1.80, 0.45), ('RCA', 0.95, 0.38)]


def sha(path):
    with Path(path).open('rb') as f:
        return hashlib.file_digest(f, 'sha256').hexdigest()


def frame(path_bytes, arc):
    matches = re.findall(rb'<pos x="([^"]+)" y="([^"]+)" z="([^"]+)"', path_bytes)
    p = np.array([[float(v) for v in row] for row in matches], dtype=float)
    if p.ndim != 2 or p.shape[1] != 3 or len(p) < 2 or not np.isfinite(p).all():
        raise ValueError('invalid path')
    lengths = np.linalg.norm(np.diff(p, axis=0), axis=1)
    if np.any(lengths <= 0) or not np.isfinite(arc):
        raise ValueError('degenerate path')
    s = np.r_[0., np.cumsum(lengths)]
    if arc-0.05 < 0 or arc+0.05 > s[-1]:
        raise ValueError('cut outside path')
    def position(at):
        return np.array([np.interp(at, s, p[:, k]) for k in range(3)])
    center = position(arc)
    direction = position(arc+0.05)-position(arc-0.05)
    length = np.linalg.norm(direction)
    if not np.isfinite(length) or length <= 0:
        raise ValueError('zero tangent')
    return center, direction/length


def _basis(normal):
    axis = np.eye(3)[np.argmin(np.abs(normal))]
    u = np.cross(normal, axis); u /= np.linalg.norm(u)
    return u, np.cross(normal, u)


def _origin_inside(poly):
    x, y = poly[:, 0], poly[:, 1]
    xn, yn = np.roll(x, -1), np.roll(y, -1)
    hit = (y > 0) != (yn > 0)
    xhit = x[hit]+(-y[hit])*(xn[hit]-x[hit])/(yn[hit]-y[hit])
    return bool(np.count_nonzero(xhit > 0) % 2)


def sections(points, faces, labels, center, normal, radius, tolerance=1e-10):
    points, faces, labels = np.asarray(points, float), np.asarray(faces), np.asarray(labels)
    center, normal = np.asarray(center, float), np.asarray(normal, float)
    if (points.ndim != 2 or points.shape[1] != 3 or faces.ndim != 2 or faces.shape[1] != 3
            or labels.shape != (len(faces),) or not np.issubdtype(faces.dtype, np.integer)
            or np.any(faces < 0) or np.any(faces >= len(points)) or not np.isfinite(points).all()
            or center.shape != (3,) or normal.shape != (3,) or not np.isfinite(center).all()
            or not np.isfinite(normal).all() or abs(np.linalg.norm(normal)-1) > 1e-10
            or not np.isfinite(radius) or radius <= 0 or tolerance <= 0):
        raise ValueError('invalid section input')
    signed = (points-center) @ normal
    used = np.unique(faces)
    if np.any(np.abs(signed[used]) <= tolerance):
        raise ValueError('boundary vertex touches plane')
    sides = signed[faces]
    chosen = np.flatnonzero((np.min(sides, axis=1) < 0) & (np.max(sides, axis=1) > 0))
    if not len(chosen):
        raise ValueError('no plane intersection')
    triples = faces[chosen]
    pairs = triples[:, [[0, 1], [1, 2], [2, 0]]]
    crossed = signed[pairs[:, :, 0]]*signed[pairs[:, :, 1]] < 0
    if not np.all(crossed.sum(axis=1) == 2):
        raise ValueError('ambiguous triangle')
    edge_pairs = np.sort(pairs[crossed].reshape(-1, 2), axis=1)
    edges, inverse = np.unique(edge_pairs, axis=0, return_inverse=True)
    segments = inverse.reshape(-1, 2)
    if np.any(segments[:, 0] == segments[:, 1]) or len(np.unique(np.sort(segments, axis=1), axis=0)) != len(segments):
        raise ValueError('degenerate or duplicate segment')
    s0, s1 = signed[edges[:, 0]], signed[edges[:, 1]]
    xyz = points[edges[:, 0]]+(s0/(s0-s1))[:, None]*(points[edges[:, 1]]-points[edges[:, 0]])
    adj = [[] for _ in range(len(edges))]
    for i, (a, b) in enumerate(segments):
        adj[int(a)].append((int(b), i)); adj[int(b)].append((int(a), i))
    if any(len(a) != 2 for a in adj):
        raise ValueError('section graph is not closed degree two')
    loops = []; unseen = set(range(len(edges))); u, v = _basis(normal)
    while unseen:
        start = min(unseen); prev = -1; current = start; path = []; segment_ids = []
        while True:
            if current not in unseen:
                raise ValueError('section loop self-intersection')
            unseen.remove(current); path.append(current)
            choices = [(n, i) for n, i in adj[current] if n != prev]
            if len(choices) != (2 if prev == -1 else 1):
                raise ValueError('ambiguous loop traversal')
            nxt, segment = min(choices); segment_ids.append(segment)
            prev, current = current, nxt
            if current == start:
                break
        if len(path) < 3:
            raise ValueError('short loop')
        poly = xyz[path]; q = np.column_stack(((poly-center)@u, (poly-center)@v))
        qn = np.roll(q, -1, axis=0); delta = qn-q
        length2 = np.sum(delta*delta, axis=1)
        if np.any(length2 <= tolerance*tolerance):
            raise ValueError('zero-length segment')
        t = np.clip(-np.sum(q*delta, axis=1)/length2, 0, 1)
        min_edge = float(np.min(np.linalg.norm(q+t[:, None]*delta, axis=1)))
        max_vertex = float(np.max(np.linalg.norm(q, axis=1)))
        area = .5*abs(float(np.sum(q[:, 0]*qn[:, 1]-q[:, 1]*qn[:, 0])))
        inside = _origin_inside(q)
        loops.append({'edge_keys': edges[path].tolist(), 'points': poly.tolist(),
                      'segments': len(path), 'area_source_squared': area,
                      'perimeter_source': float(np.sqrt(length2).sum()),
                      'minimum_edge_distance_source': min_edge, 'maximum_vertex_distance_source': max_vertex,
                      'center_enclosed': inside, 'face_labels': sorted(set(map(int, labels[chosen[segment_ids]]))),
                      'disk_intersects_or_enclosed': bool(min_edge <= radius or inside),
                      'fully_within_disk': bool(max_vertex <= radius)})
    selected = [i for i, loop in enumerate(loops) if loop['disk_intersects_or_enclosed']]
    accepted = len(selected) == 1 and loops[selected[0]]['fully_within_disk']
    return {'loops': loops, 'selection_count': len(selected), 'selected_loop': selected[0] if accepted else None,
            'accepted': bool(accepted), 'crossing_triangles': len(chosen)}


def main():
    parser = argparse.ArgumentParser(); parser.add_argument('--output', required=True, type=Path); args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False); start = time.monotonic()
    prep = json.loads((ROOT/'preparation.json').read_text()); acquisition = json.loads(ACQUISITION.read_text())
    assert prep['case'] == '0066_H_CORO_H' and prep['complete_disjoint_boundary_partition'] and prep['exact_solver_boundary_witness']
    assert sha(ROOT/'mesh.npz') == prep['output_sha256']['mesh.npz']
    entry = next(x for x in acquisition['assets'] if x['path'] == str(ZIP))
    assert sha(ZIP) == entry['sha256'] and entry['zip_crc_verified']
    with np.load(ROOT/'mesh.npz', allow_pickle=False) as d:
        points, faces, labels = d['positions'], d['boundary_faces'], d['boundary_labels']
    cases = []
    with zipfile.ZipFile(ZIP) as z:
        for name, arc, radius in CUTS:
            data = z.read(f'0066_H_CORO_H/Paths/{name}.pth')
            center, normal = frame(data, arc)
            section = sections(points, faces, labels, center, normal, radius)
            cases.append({'name': name, 'arc_source': arc, 'selection_radius_source': radius,
                          'path_sha256': hashlib.sha256(data).hexdigest(), 'center_source': center.tolist(),
                          'normal': normal.tolist(), **section})
    result = {'schema': 'coronary-cut-section-preflight-v1', 'case': prep['case'], 'cases': cases,
              'all_candidate_cuts_accepted': all(x['accepted'] for x in cases),
              'input_sha256': {str(p): sha(p) for p in (ZIP, ACQUISITION, ROOT/'mesh.npz', ROOT/'preparation.json')},
              'plan_sha256': sha(PLAN), 'script_sha256': sha(__file__),
              'physical_units_verified': False, 'timestamps_verified': False, 'clinical_validation': False,
              'reserved_evaluation_loaded': False, 'closed_subdomain_constructed': False,
              'wall_seconds': time.monotonic()-start, 'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (args.output/'result.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'cases': [{'name': x['name'], 'accepted': x['accepted'], 'loops': len(x['loops']),
                                'selection_count': x['selection_count']} for x in cases],
                      'wall_seconds': result['wall_seconds']}))


if __name__ == '__main__':
    main()
