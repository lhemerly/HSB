#!/usr/bin/env python3
"""Scalar reconstruction of source paths and complete plane-section loops."""
import argparse
import hashlib
import json
import math
import resource
import time
import xml.etree.ElementTree as ET
import zipfile
from pathlib import Path

import numpy as np

from coronary_cut_section import ROOT, ZIP, PLAN, sha


def independent_frame(data, arc):
    text = data.decode('utf-8')
    text = text[text.find('?>')+2:] if text.lstrip().startswith('<?xml') else text
    root = ET.fromstring('<root>'+text+'</root>')
    path = [[float(p.attrib[k]) for k in ('x', 'y', 'z')]
            for p in root.findall('.//path_points/path_point/pos')]
    lengths = [0.]
    for a, b in zip(path, path[1:]):
        lengths.append(lengths[-1]+math.dist(a, b))
    def interpolate(s):
        i = next(i for i in range(1, len(lengths)) if lengths[i] >= s)
        t = (s-lengths[i-1])/(lengths[i]-lengths[i-1])
        return np.array([path[i-1][j]*(1-t)+path[i][j]*t for j in range(3)])
    center = interpolate(arc); direction = interpolate(arc+.05)-interpolate(arc-.05)
    return center, direction/np.linalg.norm(direction)


def scalar_sections(points, faces, labels, center, normal, radius):
    signed = (points-center)@normal
    edges = {}; adjacency = {}; edge_labels = {}
    for face, label in zip(faces, labels, strict=True):
        if np.min(signed[face]) >= 0 or np.max(signed[face]) <= 0:
            continue
        crossing = []
        for a, b in ((face[0], face[1]), (face[1], face[2]), (face[2], face[0])):
            a, b = int(a), int(b)
            if signed[a]*signed[b] < 0:
                key = tuple(sorted((a, b)))
                if key not in edges:
                    t = float(signed[a]/(signed[a]-signed[b]))
                    edges[key] = points[a]+t*(points[b]-points[a])
                crossing.append(key)
        assert len(crossing) == 2 and crossing[0] != crossing[1]
        a, b = crossing
        adjacency.setdefault(a, []).append(b); adjacency.setdefault(b, []).append(a)
        edge_labels[frozenset((a,b))] = int(label)
    assert adjacency and all(len(v) == 2 and v[0] != v[1] for v in adjacency.values())
    axis = np.array([1.,0.,0.]) if abs(normal[0]) < .9 else np.array([0.,1.,0.])
    u = np.cross(normal, axis); u /= np.linalg.norm(u); v = np.cross(normal, u)
    unseen = set(adjacency); loops = []
    while unseen:
        start = min(unseen); path = [start]; unseen.remove(start)
        previous = start; current = min(adjacency[start])
        while current != start:
            assert current in unseen
            unseen.remove(current); path.append(current)
            choices = [x for x in adjacency[current] if x != previous]
            assert len(choices) == 1
            previous, current = current, choices[0]
        poly = [edges[k] for k in path]
        projected = [(float((p-center)@u), float((p-center)@v)) for p in poly]
        area = perimeter = 0.; loop_labels = set(); closest = float('inf'); farthest = 0.; intersections = 0
        for i, (x, y) in enumerate(projected):
            j = (i+1)%len(path); xx, yy = projected[j]
            area += x*yy-y*xx; perimeter += math.hypot(xx-x, yy-y)
            dx, dy = xx-x, yy-y; denom = dx*dx+dy*dy
            assert denom > 0
            t = max(0., min(1., -(x*dx+y*dy)/denom))
            closest = min(closest, math.hypot(x+t*dx, y+t*dy)); farthest = max(farthest, math.hypot(x,y))
            if (y > 0) != (yy > 0) and x-y*dx/dy > 0:
                intersections += 1
            loop_labels.add(edge_labels[frozenset((path[i], path[j]))])
        loops.append({'keys': set(path), 'points': {k: edges[k] for k in path},
                      'area': abs(area)/2, 'perimeter': perimeter, 'labels': loop_labels,
                      'closest': closest, 'farthest': farthest, 'enclosed': bool(intersections % 2),
                      'intersects': closest <= radius or bool(intersections % 2), 'inside_disk': farthest <= radius})
    return loops


def main():
    parser = argparse.ArgumentParser(); parser.add_argument('--run', required=True, type=Path); args = parser.parse_args()
    start = time.monotonic(); r = json.loads((args.run/'result.json').read_text())
    assert sha(PLAN) == r['plan_sha256'] and sha('scripts/coronary_cut_section.py') == r['script_sha256']
    for p, h in r['input_sha256'].items():
        assert sha(p) == h
    with np.load(ROOT/'mesh.npz', allow_pickle=False) as d:
        points, faces, labels = d['positions'], d['boundary_faces'], d['boundary_labels']
    checked = []; max_point_error = 0.; max_area_error = 0.
    with zipfile.ZipFile(ZIP) as z:
        for case in r['cases']:
            data = z.read(f"0066_H_CORO_H/Paths/{case['name']}.pth")
            assert hashlib.sha256(data).hexdigest() == case['path_sha256']
            center, normal = independent_frame(data, case['arc_source'])
            np.testing.assert_allclose(center, case['center_source'], rtol=0, atol=1e-12)
            np.testing.assert_allclose(normal, case['normal'], rtol=0, atol=1e-12)
            actual = scalar_sections(points, faces, labels, center, normal, case['selection_radius_source'])
            expected = case['loops']; assert len(actual) == len(expected)
            matched = set()
            for loop in expected:
                keys = {tuple(x) for x in loop['edge_keys']}
                candidates = [i for i, value in enumerate(actual) if value['keys'] == keys]
                assert len(candidates) == 1 and candidates[0] not in matched
                matched.add(candidates[0]); value = actual[candidates[0]]
                assert value['labels'] == set(loop['face_labels'])
                assert value['enclosed'] == loop['center_enclosed'] and value['intersects'] == loop['disk_intersects_or_enclosed'] and value['inside_disk'] == loop['fully_within_disk']
                assert abs(value['closest']-loop['minimum_edge_distance_source']) <= 1e-9
                assert abs(value['farthest']-loop['maximum_vertex_distance_source']) <= 1e-9
                area_error = abs(value['area']-loop['area_source_squared']); max_area_error = max(max_area_error, area_error)
                assert area_error <= 1e-9 and abs(value['perimeter']-loop['perimeter_source']) <= 1e-9
                for key, point in zip(loop['edge_keys'], loop['points'], strict=True):
                    error = float(np.linalg.norm(value['points'][tuple(key)]-point)); max_point_error = max(max_point_error, error)
                    assert error <= 1e-9
            chosen = [i for i, loop in enumerate(expected) if loop['disk_intersects_or_enclosed']]
            assert len(chosen) == case['selection_count']
            assert case['accepted'] == (len(chosen) == 1 and expected[chosen[0]]['fully_within_disk'])
            checked.append({'name': case['name'], 'loops': len(actual), 'edge_vertices': sum(len(x['keys']) for x in actual),
                            'selected_loop': case['selected_loop'], 'accepted': case['accepted']})
    result = {'schema': 'coronary-cut-section-audit-v1', 'passed': True,
              'diagnostic_sha256': sha(args.run/'result.json'), 'audit_script_sha256': sha(__file__),
              'cases': checked, 'max_point_error_source': max_point_error, 'max_area_error_source_squared': max_area_error,
              'physical_units_verified': False, 'timestamps_verified': False, 'clinical_validation': False,
              'closed_subdomain_constructed': False, 'reserved_evaluation_loaded': False,
              'wall_seconds': time.monotonic()-start, 'peak_rss_kib': resource.getrusage(resource.RUSAGE_SELF).ru_maxrss}
    (args.run/'audit.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n'); print(json.dumps(result))


if __name__ == '__main__':
    main()
