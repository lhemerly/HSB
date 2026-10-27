#!/usr/bin/env python3
"""Rebuild pressure-link inventory directly from saved lattice arrays."""
import hashlib
import json
import math
import sys
from collections import Counter
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
RUN = Path('/dev/shm/heart-oblique-exact-cap-v1')
RUN_SHA = '6eb71fe319389e2993bbc3e2d9e5aa1a85e6e1175a873a4119edfd153ce62d43'
VECTORS = [(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,-1,0),(0,0,1),(0,0,-1),
           (1,1,0),(-1,-1,0),(1,-1,0),(-1,1,0),(1,0,1),(-1,0,-1),(1,0,-1),(-1,0,1),
           (0,1,1),(0,-1,-1),(0,1,-1),(0,-1,1)]


def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    work = Path(sys.argv[1]); analysis = json.loads((work / 'analysis.json').read_text())
    assert sha(RUN / 'run.json') == RUN_SHA == analysis['run_sha256']
    assert sha(ROOT / 'scripts/pressure_oblique_linkwise_feasibility.py') == analysis['analysis_sha256']
    assert sha(ROOT / 'docs/pressure-oblique-linkwise-feasibility-plan.md') == analysis['plan_sha256']
    run = json.loads((RUN / 'run.json').read_text()); result = {}
    for case, recorded in analysis['cases'].items():
        meta = run['cases'][case]; source = ROOT / meta['source']
        for name, digest in meta['input_hashes'].items(): assert sha(source / name) == digest
        config = json.loads((source / 'report.json').read_text()); nx, ny, nz = config['dimensions']; nplane = nx*ny; h = config['spacing_m']
        ids = np.fromfile(source / 'indices.u32', '<u4'); pulls = np.fromfile(source / 'sources.u32', '<u4').reshape(-1,19)
        fluid = np.fromfile(source / 'original.u8', 'u1'); nodes = np.fromfile(source / 'nodes.u32', '<u4').reshape(-1,3)
        frac = np.fromfile(source / 'fractions.f64', '<f8').reshape(-1,2)
        node_map = {int(n[0]): (int(n[2]), int(n[1]), float(q[0])) for n,q in zip(nodes,frac) if int(n[0]) < nplane}
        def point(x, y):
            px = (x + .5 - nx/2 + config['phase_x_h'])*h; py = (y + .5 - ny/2 + config['phase_y_h'])*h
            return px*config['cos'] + py*config['sin'] + .008, -px*config['sin'] + py*config['cos'] + .002
        rows = []; missing_reasons = Counter()
        for index in range(len(ids)):
            cell = int(ids[index]); x = cell % nx; y = cell // nx % ny
            if cell >= nplane or not fluid[cell]: continue
            s0, y0 = point(x,y)
            for direction, (dx,dy,dz) in enumerate(VECTORS[1:], 1):
                slot = int(pulls[index,direction]); neighbor_dense = int(ids[slot//19]) % nplane
                if neighbor_dense not in node_map: continue
                assert slot % 19 == direction and neighbor_dense == (y-dy)*nx + x-dx
                port, adjacent, chosen = node_map[neighbor_dense]
                s1, y1 = point(x-dx,y-dy); boundary = 0. if port == 1 else .016
                cap = (boundary-s0)/(s1-s0) if s1 != s0 else None
                wall = None
                if y1 <= 0 and y1 != y0: wall = (0-y0)/(y1-y0)
                elif y1 >= .004 and y1 != y0: wall = (.004-y0)/(y1-y0)
                kind = ('invalid_cap' if cap is None or not 0 < cap <= 1+1e-12 else
                        'cap_first' if wall is None or cap < wall-1e-10 else
                        'tied' if abs(cap-wall) <= 1e-10 else 'wall_first')
                inward = []
                for step in (1,2):
                    xx, yy = x+step*dx, y+step*dy; dense = yy*nx+xx
                    allowed = 0 <= xx < nx and 0 <= yy < ny
                    present = allowed and bool(fluid[dense]); inward.append(dense if present else None)
                    if step == 1 and kind == 'cap_first' and not present:
                        if not allowed: why = 'outside_grid'
                        else:
                            s, r = point(xx,yy)
                            why = 'outside_wall' if not 0 < r < .004 else ('outside_cap' if not 0 < s < .016 else 'unresolved_mask')
                        missing_reasons[why] += 1
                rows.append({'cell':cell,'direction':direction,'ghost':neighbor_dense,'port':port,'fraction':cap,
                             'wall_fraction':wall,'classification':kind,'inward_one':inward[0],'inward_two':inward[1],
                             'selected_adjacent':adjacent,'selected_fraction':chosen})
        rows.sort(key=lambda x:(x['cell'],x['direction'])); saved = recorded['links']; assert len(rows) == len(saved)
        maximum = 0.
        for left,right in zip(rows,saved):
            for key in ('cell','direction','ghost','port','classification','inward_one','inward_two','selected_adjacent'):
                assert left[key] == right[key]
            for key in ('fraction','wall_fraction','selected_fraction'):
                a,b=left[key],right[key]
                assert (a is None) == (b is None)
                if a is not None: maximum=max(maximum,abs(a-b))
        assert maximum <= 1e-12 and len({(x['cell'],x['direction']) for x in rows}) == len(rows)
        cap = [x for x in rows if x['classification'] == 'cap_first']; ghosts=Counter(x['ghost'] for x in rows)
        expected = {'links':len(rows),'by_classification':dict(sorted(Counter(x['classification'] for x in rows).items())),
                    'cap_first_per_port':{str(p):sum(x['port']==p for x in cap) for p in (1,2)},
                    'cap_first_one_inward':sum(x['inward_one'] is not None for x in cap),
                    'cap_first_two_inward':sum(x['inward_one'] is not None and x['inward_two'] is not None for x in cap),
                    'cap_first_below_quarter':sum(x['fraction']<.25 for x in cap),
                    'pressure_ghosts':len(node_map),'pressure_ghosts_with_links':len(ghosts),'maximum_links_per_ghost':max(ghosts.values())}
        summary=recorded['summary']
        for key,value in expected.items(): assert summary[key] == value
        for key,value in [('cap_first_min_fraction',min(x['fraction'] for x in cap)),('cap_first_max_fraction',max(x['fraction'] for x in cap)),
                          ('max_fraction_difference_from_selected',max(abs(x['fraction']-x['selected_fraction']) for x in cap))]:
            assert abs(summary[key]-value)<=1e-12
        result[case]={'links_verified':len(rows),'maximum_fraction_discrepancy':maximum,'missing_first_neighbor_reasons':dict(missing_reasons)}
    audit={'schema':'pressure-oblique-linkwise-feasibility-audit-v1','status':'passed','analysis_sha256':sha(work/'analysis.json'),
           'audit_sha256':sha(Path(__file__)),'run_sha256':RUN_SHA,'cases':result}
    (work/'audit.json').write_text(json.dumps(audit,indent=2)+'\n'); print(json.dumps(audit,indent=2))


if __name__ == '__main__': main()
