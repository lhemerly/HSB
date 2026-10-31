#!/usr/bin/env python3
"""Prepare source-informed CEPS stimulus inputs; this does not execute CEPS."""
import collections
import fractions
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import xml.etree.ElementTree as ET


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def prepare(source, output):
    checker = Path(__file__).with_name('check_br77_slab_export.py')
    subprocess.run([sys.executable, str(checker), str(source)], check=True, capture_output=True)
    piece = ET.parse(source / 'slab.vtu').find('./UnstructuredGrid/Piece')
    coords = [float(x) for x in piece.find('./Points/DataArray').text.split()]
    points = list(zip(coords[::3], coords[1::3], coords[2::3], strict=True))
    flat = [int(x) for x in piece.find('./Cells/DataArray[@Name="connectivity"]').text.split()]
    cells = list(zip(flat[::4], flat[1::4], flat[2::4], flat[3::4], strict=True))
    labels = [int(x) for x in piece.find('./CellData/DataArray[@Name="stim_region"]').text.split()]
    incidence = [0] * len(points)
    selected = [0] * len(points)
    first_volume = None
    for cell, label in zip(cells, labels, strict=True):
        a, b, c, d = (points[i] for i in cell)
        u, v, w = ([q[j] - a[j] for j in range(3)] for q in (b, c, d))
        volume = (u[0]*(v[1]*w[2]-v[2]*w[1]) - u[1]*(v[0]*w[2]-v[2]*w[0]) + u[2]*(v[0]*w[1]-v[1]*w[0])) / 6
        if first_volume is None:
            first_volume = volume
        if not math.isfinite(volume) or volume <= 0 or abs(volume / first_volume - 1) > 1e-12:
            raise ValueError('the rational-count projection requires uniform positive tetrahedra')
        for node in cell:
            incidence[node] += 1
            selected[node] += label == 1
    if any(count == 0 for count in incidence):
        raise ValueError('unused node')
    ratios = [fractions.Fraction(s, n) for s, n in zip(selected, incidence, strict=True)]
    distinct = sorted(set(ratios) - {fractions.Fraction(0)})
    if not distinct or len(distinct) > 60:
        raise ValueError('unsupported number of stimulus classes')
    attrs = {ratio: 100 + i for i, ratio in enumerate(distinct)}
    point_labels = [attrs.get(ratio, -1) for ratio in ratios]
    groups = []
    for ratio in distinct:
        groups.append({'attribute': attrs[ratio], 'numerator': ratio.numerator,
                       'denominator': ratio.denominator,
                       'amplitude_uA_per_cm2': 50.0 * float(ratio),
                       'nodes': ratios.count(ratio)})
    total = sum(s == 1 for s in labels) * first_volume
    projected = math.fsum(first_volume / 4 * sum(float(ratios[i]) for i in cell) for cell in cells)
    naive = math.fsum(first_volume / 4 * sum(ratios[i] > 0 for i in cell) for cell in cells)
    if abs(total / 1.5e-9 - 1) > 1e-12 or abs(projected / total - 1) > 1e-12 or naive <= total:
        raise ValueError('stimulus integral check failed')
    output.mkdir()
    vtk = output / 'slab-point-stimulus.vtk'
    with vtk.open('w') as stream:
        stream.write((source / 'slab.vtk').read_text())
        stream.write(f'POINT_DATA {len(points)}\nSCALARS stim_fraction_class int 1\nLOOKUP_TABLE default\n')
        stream.writelines(f'{a}\n' for a in point_labels)
    yaml = output / 'stimulus.yaml'
    with yaml.open('w') as stream:
        stream.write('stimulation:\n  volumic:\n')
        for group in groups:
            stream.write(f"    - attributes: [{group['attribute']}]\n      value:\n        type: FUNCTION\n        time:\n          profile: CONST\n          start: 0.0\n          duration: 1.0\n          amplitude: {group['amplitude_uA_per_cm2']:.17g}\n")
    manifest = {'schema': 'heart-ceps-br77-projected-stimulus-v1',
                'source_vtk_sha256': sha(source / 'slab.vtk'), 'source_vtu_sha256': sha(source / 'slab.vtu'),
                'candidate_vtk_sha256': sha(vtk), 'stimulus_yaml_sha256': sha(yaml),
                'nodes': len(points), 'cells': len(cells), 'classes': groups,
                'selected_volume_m3': total, 'projected_volume_m3': projected,
                'naive_nodal_support_volume_m3': naive,
                'naive_excess_percent': 100 * (naive / total - 1),
                'nonzero_fractional_nodes': sum(0 < x < 1 for x in ratios),
                'ceps_executed': False}
    (output / 'manifest.json').write_text(json.dumps(manifest, indent=2, sort_keys=True, allow_nan=False) + '\n')
    return manifest


if __name__ == '__main__':
    if len(sys.argv) != 3:
        raise SystemExit('usage: prepare_ceps_br77_stimulus.py EXPORTED_SLAB NEW_OUTPUT_DIR')
    print(json.dumps(prepare(Path(sys.argv[1]), Path(sys.argv[2])), sort_keys=True))
