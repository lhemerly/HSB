#!/usr/bin/env python3
"""Independently audit the documented synthetic DICOM-to-1D example."""
import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def main(segmented, measured, prepared, run):
    seg = json.loads((segmented / 'segmentation.json').read_text())
    geom = json.loads((measured / 'geometry.json').read_text())
    prep = json.loads((prepared / 'preparation.json').read_text())
    receipt = json.loads((run / 'execution.json').read_text())
    assert seg['surface']['sha256'] == sha(segmented / 'surface.vtp') == geom['surface_sha256']
    assert prep['geometry_sha256'] == sha(measured / 'geometry.json') == sha(prepared / 'geometry.json')
    assert prep['case_sha256'] == sha(prepared / 'case.in') == receipt['source_sha256']
    assert receipt['status'] == 'passed'
    sections = geom['sections']
    length = sum(s['length_m'] for s in sections)
    area = math.sqrt(length / sum(s['length_m'] / s['area_m2']**2 for s in sections))
    assert len(sections) == 3
    assert math.isclose(prep['total_length_m'], length, rel_tol=1e-14)
    assert math.isclose(prep['equivalent_area_m2'], area, rel_tol=1e-14)
    assert math.isclose(prep['length_in_case_units'], length*100, rel_tol=1e-14)
    assert math.isclose(prep['area_in_case_units'], area*10000, rel_tol=1e-14)
    fields = {}
    for name in ('pressure', 'flow', 'area'):
        rows = [[float(x) for x in line.split()] for line in (run / f'results_tube_rcr_seg0_{name}.dat').read_text().splitlines()]
        assert len(rows) == 51 and all(len(row) == 2 and all(math.isfinite(x) for x in row) for row in rows)
        fields[name] = rows
    with (run / 'results.csv').open(newline='') as f:
        rows = list(csv.DictReader(f))
    assert len(rows) == 102
    for row in rows:
        assert row['segment'] == 'seg0'
        i, j = int(row['node_index']), int(row['saved_index'])
        assert all(float(row[key]) == fields[key][i][j] for key in fields)
    log = (run / 'solver.log').read_text()
    assert not re.search(r'^\s*error:', log, flags=re.I | re.M)
    assert not re.search(r'warning|not converg', log, flags=re.I)
    assert log.count('  Time = ') == 1000 and 'Completed!' in log
    # Assumptions inherited from the synthetic template: Q=100, outlet R=100,
    # viscosity=.04. This is the quasi-rigid analytic limit, not an exact wall model.
    cgs_length, cgs_area = length*100, area*10000
    analytic = 100*(100 + 8*math.pi*.04*cgs_length/cgs_area**2)
    actual = fields['pressure'][0][-1]
    relative_error = abs(actual-analytic)/analytic
    assert relative_error < 1e-5
    assert abs(fields['pressure'][-1][-1]-10000) < .01
    assert abs(fields['flow'][-1][-1]-100) < 1e-6
    print(json.dumps({'status': 'passed', 'sections': len(sections), 'length_cm': cgs_length, 'equivalent_area_cm2': cgs_area, 'rows': len(rows), 'time_steps': 1000, 'inlet_pressure': actual, 'analytic_inlet_pressure': analytic, 'relative_error': relative_error, 'scope': 'synthetic plumbing and quasi-rigid analytic check; not patient or clinical validation'}, indent=2))


if __name__ == '__main__':
    if len(sys.argv) != 5:
        raise SystemExit('usage: audit_prepared_oned_demo.py SEGMENTED MEASURED PREPARED RUN')
    main(*map(Path, sys.argv[1:]))
