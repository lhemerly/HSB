#!/usr/bin/env python3
"""Enumerate pressure-link geometry and inward stencil coverage."""
import hashlib
import json
import sys
from collections import Counter
from pathlib import Path

import numpy as np
from audit_sparse_pressure_replay import C

ROOT = Path(__file__).resolve().parents[1]
RUN = Path('/dev/shm/heart-oblique-exact-cap-v1')
RUN_SHA = '6eb71fe319389e2993bbc3e2d9e5aa1a85e6e1175a873a4119edfd153ce62d43'
L = .016
H = .004


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    dest = Path(sys.argv[1]); dest.mkdir()
    assert sha(RUN / 'run.json') == RUN_SHA
    run = json.loads((RUN / 'run.json').read_text()); cases = {}
    for name in ('n8-1x-exact', 'n16-1x-exact'):
        meta = run['cases'][name]; source = ROOT / meta['source']
        for name_in, digest in meta['input_hashes'].items(): assert sha(source / name_in) == digest
        r = json.loads((source / 'report.json').read_text()); nx, ny, nz = r['dimensions']; plane = nx * ny; h = r['spacing_m']
        idx = np.fromfile(source / 'indices.u32', '<u4'); src = np.fromfile(source / 'sources.u32', '<u4').reshape(-1, 19)
        original = np.fromfile(source / 'original.u8', 'u1'); nodes = np.fromfile(source / 'nodes.u32', '<u4').reshape(-1, 3)
        fractions = np.fromfile(source / 'fractions.f64', '<f8').reshape(-1, 2)
        mask = nodes[:, 0] < plane; nodes = nodes[mask]; fractions = fractions[mask]
        ghost_map = {int(n[0]): (int(n[2]), int(n[1]), float(q[0])) for n, q in zip(nodes, fractions)}
        assert len(ghost_map) == len(nodes)
        def coords(cell):
            x = (cell % nx + .5 - nx / 2 + r['phase_x_h']) * h
            y = (cell // nx % ny + .5 - ny / 2 + r['phase_y_h']) * h
            return x*r['cos'] + y*r['sin'] + L/2, -x*r['sin'] + y*r['cos'] + H/2
        links = []; seen = set()
        for row, cell0 in enumerate(idx):
            cell = int(cell0)
            if cell >= plane or not original[cell]: continue
            axial, radial = coords(cell); assert 0 < axial < L and 0 < radial < H
            for q in range(1, 19):
                src_flat = int(src[row, q]); target = int(idx[src_flat // 19]) % plane
                if target not in ghost_map: continue
                assert src_flat % 19 == q
                dx, dy, dz = map(int, C[q]); x, y = cell % nx, cell // nx % ny
                assert target == (y - dy) * nx + x - dx
                port, selected_adj, selected_fraction = ghost_map[target]
                ds = -h * (dx*r['cos'] + dy*r['sin']); dr = -h * (-dx*r['sin'] + dy*r['cos'])
                cap = ((0. if port == 1 else L) - axial) / ds if ds != 0 else None
                wall = None
                if dr < 0 and radial + dr <= 0: wall = -radial/dr
                elif dr > 0 and radial + dr >= H: wall = (H-radial)/dr
                if cap is None or not 0 < cap <= 1 + 1e-12: kind = 'invalid_cap'
                elif wall is None or cap < wall - 1e-10: kind = 'cap_first'
                elif abs(cap - wall) <= 1e-10: kind = 'tied'
                else: kind = 'wall_first'
                neighbors = []
                for k in (1, 2):
                    xx, yy = x + k*dx, y + k*dy
                    dense = yy*nx + xx
                    neighbors.append(int(dense) if 0 <= xx < nx and 0 <= yy < ny and original[dense] else None)
                key = (cell, q); assert key not in seen; seen.add(key)
                links.append({'cell': cell, 'direction': q, 'ghost': target, 'port': port,
                              'fraction': cap, 'wall_fraction': wall, 'classification': kind,
                              'inward_one': neighbors[0], 'inward_two': neighbors[1],
                              'selected_adjacent': selected_adj, 'selected_fraction': selected_fraction})
        links.sort(key=lambda x: (x['cell'], x['direction']))
        counts = Counter(x['classification'] for x in links); multiplicity = Counter(x['ghost'] for x in links)
        caplinks = [x for x in links if x['classification'] == 'cap_first']
        summary = {'links': len(links), 'by_classification': dict(sorted(counts.items())),
                   'cap_first_per_port': {str(k): sum(x['port'] == k for x in caplinks) for k in (1, 2)},
                   'cap_first_one_inward': sum(x['inward_one'] is not None for x in caplinks),
                   'cap_first_two_inward': sum(x['inward_one'] is not None and x['inward_two'] is not None for x in caplinks),
                   'cap_first_below_quarter': sum(x['fraction'] < .25 for x in caplinks),
                   'cap_first_min_fraction': min(x['fraction'] for x in caplinks),
                   'cap_first_max_fraction': max(x['fraction'] for x in caplinks),
                   'max_fraction_difference_from_selected': max(abs(x['fraction'] - x['selected_fraction']) for x in caplinks),
                   'pressure_ghosts': len(nodes), 'pressure_ghosts_with_links': len(multiplicity),
                   'maximum_links_per_ghost': max(multiplicity.values())}
        cases[name] = {'summary': summary, 'links': links}
    out = {'schema': 'pressure-oblique-linkwise-feasibility-v1', 'run_sha256': RUN_SHA,
           'analysis_sha256': sha(Path(__file__)), 'plan_sha256': sha(ROOT / 'docs/pressure-oblique-linkwise-feasibility-plan.md'),
           'cases': cases}
    (dest / 'analysis.json').write_text(json.dumps(out, indent=2, allow_nan=False) + '\n')
    print(json.dumps({k: v['summary'] for k, v in cases.items()}, indent=2))


if __name__ == '__main__': main()
