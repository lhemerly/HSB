#!/usr/bin/env python3
"""Audit synthetic section-network mapping, junctions, and sampled refinement."""
import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def close(a, b):
    return math.isclose(a, b, rel_tol=1e-12, abs_tol=1e-14)


def read_run(segmented, measured, case_dir, run_dir, n):
    segmentation = json.loads((segmented / 'segmentation.json').read_text())
    geometry = json.loads((measured / 'geometry.json').read_text())
    config = json.loads((case_dir / 'config.json').read_text())
    prep = json.loads((case_dir / 'preparation.json').read_text())
    receipt = json.loads((run_dir / 'execution.json').read_text())
    assert segmentation['input']['kind'] == 'synthetic demo'
    assert segmentation['surface']['sha256'] == sha(segmented / 'surface.vtp') == geometry['surface_sha256']
    assert sha(measured / 'geometry.json') == sha(case_dir / 'geometry.json') == prep['geometry_sha256']
    assert sha(case_dir / 'case.in') == prep['case_sha256'] == receipt['source_sha256']
    assert sha(case_dir / 'template.in') == prep['template_sha256']
    assert sha(case_dir / 'config.json') == prep['config_sha256']
    assert receipt['status'] == 'passed' and config['elements_per_section'] == n
    assert config['schema'] == 'heart-prepare-1d-v2'
    assert config['length_case_units_per_m'] == 100 and config['area_case_units_per_m2'] == 10000
    sections = geometry['sections']
    assert len(sections) == 3 and len(prep['piecewise_sections']) == 3
    cards = [line.split('#', 1)[0].split() for line in (case_dir / 'case.in').read_text().splitlines()]
    cards = [c for c in cards if c]
    original = [line.split('#', 1)[0].split() for line in (case_dir / 'template.in').read_text().splitlines()]
    exclude = {'NODE', 'SEGMENT', 'JOINT', 'JOINTINLET', 'JOINTOUTLET'}
    assert [c for c in original if c and c[0] not in exclude] == [c for c in cards if c[0] not in exclude]
    nodes = [c for c in cards if c[0] == 'NODE']
    segments = [c for c in cards if c[0] == 'SEGMENT']
    assert len(nodes) == 4 and len(segments) == 3
    x = 0.0
    assert nodes[0][1:] == ['0', '0', '0', '0.00000000000000000e0']
    for i, (section, card) in enumerate(zip(sections, segments)):
        length, area = section['length_m'] * 100, section['area_m2'] * 10000
        x += length
        assert card[1:3] == [f'seg0_s{i}', str(i)]
        assert close(float(card[3]), length) and int(card[4]) == n
        assert card[5:7] == [str(i), str(i+1)]
        assert close(float(card[7]), area) and close(float(card[8]), area)
        assert card[15:17] == (['RCR', 'OUTLETDATA'] if i == 2 else ['NOBOUND', 'NONE'])
        assert nodes[i+1][1:4] == [str(i+1), '0', '0'] and close(float(nodes[i+1][4]), x)
    for i in (1, 2):
        assert ['JOINT', f'J{i}', str(i), f'JI{i}', f'JO{i}'] in cards
        assert ['JOINTINLET', f'JI{i}', '1', str(i-1)] in cards
        assert ['JOINTOUTLET', f'JO{i}', '1', str(i)] in cards
    fields = {}
    for seg in range(3):
        for field in ('pressure', 'flow', 'area'):
            path = run_dir / f'results_tube_rcr_seg0_s{seg}_{field}.dat'
            record = receipt['result']['segments'][seg]
            assert record['segment'] == f'seg0_s{seg}' and record[f'{field}_sha256'] == sha(path)
            rows = [[float(x) for x in line.split()] for line in path.read_text().splitlines()]
            assert len(rows) == n+1 and all(len(row) == 2 and all(math.isfinite(v) for v in row) for row in rows)
            if field == 'area':
                assert all(v > 0 for row in rows for v in row)
                assert all(close(row[0], sections[seg]['area_m2']*10000) for row in rows)
            fields[seg, field] = rows
    with (run_dir / 'results.csv').open(newline='') as f:
        rows = list(csv.DictReader(f))
    assert receipt['result']['csv_sha256'] == sha(run_dir / 'results.csv')
    assert len(rows) == 3*(n+1)*2
    seen = set()
    for row in rows:
        seg = int(row['segment'].removeprefix('seg0_s'))
        node, sample = int(row['node_index']), int(row['saved_index'])
        assert 0 <= seg < 3 and 0 <= node <= n and 0 <= sample < 2
        assert (seg, node, sample) not in seen
        seen.add((seg, node, sample))
        assert all(float(row[field]) == fields[seg, field][node][sample] for field in ('pressure', 'flow', 'area'))
    log = (run_dir / 'solver.log').read_text()
    assert not re.search(r'\berror:|warning|not converg', log, re.I)
    times = [float(x) for x in re.findall(r'Time\s*=\s*([0-9.eE+-]+)', log)]
    assert len(times) == 1000 and 'Completed!' in log
    assert all(abs(t-(i+1)*.001) < 1e-8 for i, t in enumerate(times))
    junctions = {}
    for field, limit in (('flow', 1e-5), ('pressure', .01)):
        max_diff = max(abs(fields[j-1, field][-1][t] - fields[j, field][0][t]) for j in (1, 2) for t in (0, 1))
        assert max_diff < limit
        junctions[field] = max_diff
    analytical = 100*(100 + sum(8*math.pi*.04*(s['length_m']*100)/(s['area_m2']*10000)**2 for s in sections))
    inlet = fields[0, 'pressure'][0][-1]
    assert abs(inlet-analytical) < .1
    assert abs(fields[2, 'flow'][-1][-1]-100) < 1e-5
    return {'fields':fields, 'junctions':junctions, 'analytical':analytical, 'inlet':inlet,
            'rows':len(rows), 'config_except_mesh':{k:v for k,v in config.items() if k != 'elements_per_section'}, 'template_sha256':prep['template_sha256'], 'solver_sha256':receipt['solver_sha256'], 'case_sha256':prep['case_sha256'],
            'csv_sha256':sha(run_dir/'results.csv'), 'log_sha256':sha(run_dir/'solver.log')}


def main(paths):
    segmented, measured = paths[:2]
    runs = {n:read_run(segmented, measured, case, run, n) for n, (case, run) in zip((4, 8, 16), zip(paths[2::2], paths[3::2]))}
    assert len({v['solver_sha256'] for v in runs.values()}) == 1
    assert len({v['template_sha256'] for v in runs.values()}) == 1
    assert all(v['config_except_mesh'] == runs[4]['config_except_mesh'] for v in runs.values())
    refinement = {}
    for coarse, fine in ((4, 8), (8, 16)):
        values = {}
        for field, limit in (('pressure', .5), ('flow', 1e-5)):
            diff = max(abs(runs[coarse]['fields'][seg, field][node][1] - runs[fine]['fields'][seg, field][node*2][1]) for seg in range(3) for node in range(coarse+1))
            assert diff < limit
            values[field] = diff
        refinement[f'{coarse}_to_{fine}'] = values
    for run in runs.values():
        del run['fields']
    print(json.dumps({'status':'passed', 'runs':runs, 'refinement_max_absolute':refinement,
                      'scope':'synthetic steady case, initial/final states only; not patient or clinical validation'}, indent=2))


if __name__ == '__main__':
    if len(sys.argv) != 9:
        raise SystemExit('usage: audit_section_network_demo.py SEGMENTED MEASURED CASE4 RUN4 CASE8 RUN8 CASE16 RUN16')
    main(list(map(Path, sys.argv[1:])))
