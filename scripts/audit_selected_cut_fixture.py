#!/usr/bin/env python3
"""Independently check a selected cut on a synthetic connected U mesh."""
import argparse
from collections import Counter, defaultdict, deque
import hashlib
import itertools
import json
import math
from pathlib import Path

from audit_conforming_cut_fixture import area, cross, dot, sub, volume


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('fixture', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    groups = defaultdict(lambda: {'v': {}, 'c': {}, 'b': {}})
    selected = set(); pairs = []; seed = None
    for line in args.fixture.read_text().splitlines():
        row = line.split()
        if row[0] == 'seed' and len(row) == 2 and seed is None:
            seed = int(row[1])
        elif row[0] == 's' and len(row) == 2:
            if int(row[1]) in selected: raise ValueError('duplicate selected cell')
            selected.add(int(row[1]))
        elif row[0] == 'p' and len(row) == 5:
            pairs.append(tuple(map(int, row[1:])))
        elif row[0] in ('v', 'c', 'b') and len(row) >= 4:
            kind, group, index = row[0], row[1], int(row[2])
            if index in groups[group][kind]: raise ValueError('duplicate index')
            groups[group][kind][index] = row[3:]
        else: raise ValueError('invalid row')
    if seed is None or set(groups) != {'source', 'd0', 'd1'}:
        raise ValueError('unexpected domains')
    for group in groups.values():
        for entries in group.values():
            if sorted(entries) != list(range(len(entries))): raise ValueError('noncontiguous indices')
    source = groups['source']
    points = [tuple(map(float, source['v'][i])) for i in range(len(source['v']))]
    cells = [tuple(map(int, source['c'][i])) for i in range(len(source['c']))]
    if any(len(p) != 3 or not all(map(math.isfinite, p)) for p in points) or any(len(c) != 4 or len(set(c)) != 4 or any(v >= len(points) or v < 0 for v in c) for c in cells):
        raise ValueError('invalid source')
    original_faces = defaultdict(list)
    for i, c in enumerate(cells):
        for face in itertools.combinations(c, 3): original_faces[tuple(sorted(face))].append(i)
    if any(len(v) not in (1, 2) for v in original_faces.values()): raise ValueError('nonmanifold source')
    original_boundary = sorted(f for f, owners in original_faces.items() if len(owners) == 1)
    crossing = {i for i, c in enumerate(cells) if min(points[v][1] for v in c) < .3 < max(points[v][1] for v in c)}
    graph = defaultdict(set)
    for face, owners in original_faces.items():
        if len(owners) == 2 and min(points[v][1] for v in face) < .3 < max(points[v][1] for v in face):
            graph[owners[0]].add(owners[1]); graph[owners[1]].add(owners[0])
    if seed not in crossing: raise ValueError('seed does not cross')
    expected = {seed}; queue = deque([seed])
    while queue:
        for adjacent in graph[queue.popleft()]:
            if adjacent not in expected: expected.add(adjacent); queue.append(adjacent)
    if selected != expected or any(any(points[v][0] > 1 for v in cells[i]) for i in selected):
        raise ValueError('selected crossing component mismatch')
    if abs(sum(volume([points[v] for v in cell]) for cell in cells)-7.) > 1e-12:
        raise ValueError('unexpected source volume')
    parent_vol = [0.] * len(cells); parent_integral = [0.] * len(cells); boundary_area = [0.] * len(original_boundary)
    values = [(i * 17 % 23) - 11. for i in range(len(points))]
    side_volumes = {}; cap_faces = {}; max_vertex_error = 0.; copied = Counter()
    for name in ('d0', 'd1'):
        group = groups[name]; verts = {}; field = {}; support = {}
        for i, row in group['v'].items():
            xyz = tuple(map(float, row[:3])); kind = row[3]
            if len(xyz) != 3 or not all(map(math.isfinite, xyz)): raise ValueError('invalid vertex')
            if kind == 'o' and len(row) == 5:
                index = int(row[4]); weights = {index: 1.}
            elif kind == 'e' and len(row) == 7:
                lo, hi, t = int(row[4]), int(row[5]), float(row[6])
                if not 0 <= lo < hi < len(points) or not 0 < t < 1: raise ValueError('invalid edge')
                weights = {lo: 1-t, hi: t}
            elif kind == 'i' and len(row) == 9:
                parent = int(row[4]); w = list(map(float, row[5:]))
                if not 0 <= parent < len(cells) or any(not math.isfinite(t) or t < 0 for t in w) or abs(sum(w)-1) > 1e-13: raise ValueError('invalid interior provenance')
                weights = dict(zip(cells[parent], w))
            else: raise ValueError('invalid vertex source')
            if any(i < 0 or i >= len(points) for i in weights): raise ValueError('source vertex range')
            q = tuple(sum(points[j][k]*w for j, w in weights.items()) for k in range(3))
            error = max(abs(x-y) for x,y in zip(xyz,q)); max_vertex_error = max(error,max_vertex_error)
            if error > 1e-13: raise ValueError('vertex reconstruction mismatch')
            verts[i] = xyz; field[i] = sum(values[j]*w for j,w in weights.items()); support[i] = set(weights)
        faces = defaultdict(list); side_volumes[name] = 0.
        for i, row in group['c'].items():
            if len(row) != 5: raise ValueError('invalid child cell')
            c = tuple(map(int, row[:4])); parent = int(row[4])
            if not 0 <= parent < len(cells) or len(set(c)) != 4 or any(v not in verts or not support[v].issubset(cells[parent]) for v in c): raise ValueError('child provenance mismatch')
            v = volume([verts[j] for j in c]);
            if not math.isfinite(v) or v <= 0: raise ValueError('degenerate child')
            side_volumes[name] += v; parent_vol[parent] += v; copied[parent] += 1
            parent_integral[parent] += v * sum(field[j] for j in c)/4
            for face in itertools.combinations(c, 3): faces[tuple(sorted(face))].append(i)
        if any(len(owners) not in (1,2) for owners in faces.values()): raise ValueError('nonmanifold output face')
        cell_graph = defaultdict(set)
        for owners in faces.values():
            if len(owners) == 2: cell_graph[owners[0]].add(owners[1]); cell_graph[owners[1]].add(owners[0])
        seen = {0}; queue = deque([0])
        while queue:
            for adjacent in cell_graph[queue.popleft()]:
                if adjacent not in seen: seen.add(adjacent); queue.append(adjacent)
        if len(seen) != len(group['c']): raise ValueError('output domain disconnected')
        expected_boundary = {face for face, owners in faces.items() if len(owners) == 1}; reported = set(); cap_faces[name] = {}
        for i, row in group['b'].items():
            face = tuple(map(int, row[:3])); key = tuple(sorted(face))
            if key in reported or key not in expected_boundary: raise ValueError('boundary mismatch')
            reported.add(key); poly = [verts[v] for v in face]
            if row[3] == 'cap' and len(row) == 4:
                if any(abs(p[1]-.3) > 1e-13 or math.hypot(p[0]-.5,p[2]-.5) >= .8 for p in poly): raise ValueError('cap plane or disk mismatch')
                cap_faces[name][i] = (tuple(sorted(poly)), area(poly), cross(sub(poly[1],poly[0]),sub(poly[2],poly[0]))[1])
            elif row[3] == 'o' and len(row) == 5:
                original_id = int(row[4]); original = original_boundary[original_id]
                owner = int(group['c'][faces[key][0]][4])
                if not set(original).issubset(cells[owner]) or any(not support[v].issubset(original) for v in face): raise ValueError('boundary source mismatch')
                boundary_area[original_id] += area(poly)
            else: raise ValueError('invalid boundary provenance')
        if reported != expected_boundary: raise ValueError('incomplete output boundary')
    if not all(map(math.isfinite, side_volumes.values())): raise ValueError('nonfinite volumes')
    if any(abs(a-b)>1e-12 for a,b in zip(sorted(side_volumes.values()),[.3,6.7])): raise ValueError('analytic domain volume mismatch')
    for i, cell in enumerate(cells):
        original = volume([points[v] for v in cell]); expected_integral = original*sum(values[v] for v in cell)/4
        if abs(parent_vol[i]-original)>1e-12 or abs(parent_integral[i]-expected_integral)>1e-11: raise ValueError('per-parent P1 conservation mismatch')
        if all(points[v][0] >= 2 for v in cell) and copied[i] != 1: raise ValueError('opposite arm was split')
    for i, face in enumerate(original_boundary):
        if abs(boundary_area[i]-area([points[v] for v in face]))>1e-12: raise ValueError('boundary area mismatch')
    seen = set(); total_area = 0.
    for pd, pf, nd, nf in pairs:
        if pd == nd or (pd,pf) in seen or (nd,nf) in seen: raise ValueError('duplicate or same-domain cap')
        a = cap_faces['d'+str(pd)][pf]; b = cap_faces['d'+str(nd)][nf]
        if a[0] != b[0] or abs(a[1]-b[1])>1e-14 or a[2] >= 0 or b[2] <= 0: raise ValueError('cap pair mismatch')
        seen.update(((pd,pf),(nd,nf))); total_area += a[1]
    if len(seen) != sum(len(v) for v in cap_faces.values()) or abs(total_area-1)>1e-12: raise ValueError('incomplete cap pairing')
    report = {'schema':'selected-cut-u-audit-v1','status':'passed','clinical_validation':False,
              'fixture_sha256':sha(args.fixture),'audit_script_sha256':sha(Path(__file__)),
              'source_vertices':len(points),'source_cells':len(cells),'selected_cells':len(selected),
              'domains':{k:{'vertices':len(groups[k]['v']),'cells':len(groups[k]['c']),'volume':side_volumes[k]} for k in ('d0','d1')},
              'cap_pairs':len(pairs),'cap_area':total_area,'max_vertex_error_m':max_vertex_error}
    with args.output.open('x') as out:json.dump(report,out,indent=2,allow_nan=False);out.write('\n')


if __name__ == '__main__': main()
