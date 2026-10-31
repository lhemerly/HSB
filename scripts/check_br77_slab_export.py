#!/usr/bin/env python3
"""Independently audit a Heart BR77 slab VTU export and optional native decode.

This checks the artifact, not CEPS interpretation, stimulus assembly, or
simulation results. Coordinates in the file must be meters.
"""
import hashlib
import json
import math
from pathlib import Path
import struct
import sys
import xml.etree.ElementTree as ET

root = Path(sys.argv[1])
manifest = json.loads((root / 'manifest.json').read_text())
if manifest['schema'] != 'heart-br77-slab-export-v1' or manifest['source_length_unit'] != 'm':
    raise SystemExit('unexpected manifest')
r = manifest['refinement']
if r not in (1, 2, 4, 8):
    raise SystemExit('unexpected refinement')
path = root / 'slab.vtu'
piece = ET.parse(path).find('./UnstructuredGrid/Piece')
nodes = [float(x) for x in piece.find('./Points/DataArray').text.split()]
points = list(zip(nodes[::3], nodes[1::3], nodes[2::3], strict=True))
def array(section, name):
    return [int(x) for x in piece.find(f'./{section}/DataArray[@Name="{name}"]').text.split()]
flat = array('Cells', 'connectivity')
cells = list(zip(flat[::4], flat[1::4], flat[2::4], flat[3::4], strict=True))
offsets = array('Cells', 'offsets')
types = array('Cells', 'types')
labels = array('CellData', 'stim_region')
legacy_path = root / 'slab.vtk'
legacy_lines = legacy_path.read_text().splitlines()
if (len(legacy_lines) < 4 or legacy_lines[0] != '# vtk DataFile Version 3.0'
        or legacy_lines[2] != 'ASCII' or legacy_lines[3] != 'DATASET UNSTRUCTURED_GRID'):
    raise SystemExit('unexpected legacy VTK header')
tokens = iter(' '.join(legacy_lines[4:]).split())
def expect(value):
    if next(tokens, None) != value:
        raise SystemExit(f'unexpected legacy VTK token, expected {value}')
expect('POINTS')
legacy_n = int(next(tokens))
expect('double')
legacy_nodes = [float(next(tokens)) for _ in range(legacy_n * 3)]
expect('CELLS')
legacy_c = int(next(tokens))
if int(next(tokens)) != legacy_c * 5:
    raise SystemExit('unexpected legacy VTK cell length')
legacy_flat = []
for _ in range(legacy_c):
    expect('4')
    legacy_flat.extend(int(next(tokens)) for _ in range(4))
expect('CELL_TYPES')
if int(next(tokens)) != legacy_c:
    raise SystemExit('unexpected legacy VTK cell-type count')
legacy_types = [int(next(tokens)) for _ in range(legacy_c)]
expect('CELL_DATA')
if int(next(tokens)) != legacy_c:
    raise SystemExit('unexpected legacy VTK cell-data count')
for token in ('SCALARS', 'stim_region', 'int', '1', 'LOOKUP_TABLE', 'default'):
    expect(token)
legacy_labels = [int(next(tokens)) for _ in range(legacy_c)]
if next(tokens, None) is not None:
    raise SystemExit('unexpected trailing legacy VTK content')
if legacy_nodes != nodes or legacy_flat != flat or legacy_types != types or legacy_labels != labels:
    raise SystemExit('legacy VTK differs from companion VTU')
expected_nodes = (12*r+1) * (2*r+1)**2
expected_cells = 288*r**3
if len(points) != expected_nodes or len(cells) != expected_cells or len(labels) != expected_cells:
    raise SystemExit('mesh size mismatch')
if offsets != list(range(4,4*expected_cells+1,4)) or types != [10]*expected_cells:
    raise SystemExit('unexpected connectivity layout or cell type')
if any(not all(math.isfinite(v) for v in p) for p in points):
    raise SystemExit('nonfinite coordinate')
for axis, limit in enumerate((.006,.001,.001)):
    values = [p[axis] for p in points]
    if min(values) != 0. or abs(max(values)-limit)>1e-14:
        raise SystemExit('unexpected mesh extent')
volumes = []
marked = []
used = set()
for ids, label in zip(cells, labels, strict=True):
    if len(set(ids)) != 4 or min(ids) < 0 or max(ids) >= len(points):
        raise SystemExit('invalid cell indices')
    used.update(ids)
    p = [points[i] for i in ids]
    a,b,c = [[p[i][j]-p[0][j] for j in range(3)] for i in (1,2,3)]
    det = a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
    if not math.isfinite(det) or det <= 0:
        raise SystemExit('nonpositive oriented tetrahedron')
    is_stim = all(v[0] <= .0015+1e-14 for v in p)
    if label != (1 if is_stim else 2):
        raise SystemExit('stimulus region mismatch')
    volumes.append(det/6)
    if is_stim:
        marked.append(det/6)
if len(used) != len(points):
    raise SystemExit('unused vertex')
volume, stim_volume = math.fsum(volumes), math.fsum(marked)
for actual, target in ((volume, 6e-9), (stim_volume, 1.5e-9)):
    if abs(actual-target) > target*1e-12:
        raise SystemExit('volume mismatch')
if manifest['points'] != len(points) or manifest['tetrahedra'] != len(cells) or manifest['stimulated_cells'] != len(marked):
    raise SystemExit('manifest count mismatch')
for key, actual in [('volume_m3',volume),('stimulated_volume_m3',stim_volume)]:
    if abs(manifest[key]-actual) > actual*1e-11:
        raise SystemExit('manifest volume mismatch')
if len(sys.argv) > 2:
    decoded = Path(sys.argv[2])
    raw_points = (decoded/'positions.f64').read_bytes()
    raw_cells = (decoded/'cells.u32').read_bytes()
    if raw_points != struct.pack(f'<{len(nodes)}d', *nodes) or raw_cells != struct.pack(f'<{len(flat)}I', *flat):
        raise SystemExit('Heart VTU decoder changed point or cell ordering')
    result = json.loads((decoded/'result.json').read_text())
    if result['points'] != len(points) or result['cells'] != len(cells):
        raise SystemExit('Heart VTU decoder count mismatch')
    if abs(result['volume_m3_under_declared_scale']-volume) > volume*1e-11:
        raise SystemExit('Heart VTU admission volume mismatch')
print(json.dumps({'refinement':r,'points':len(points),'cells':len(cells),'stimulated_cells':len(marked),
                  'volume_m3':volume,'stimulated_volume_m3':stim_volume,
                  'vtu_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),
                  'legacy_vtk_sha256':hashlib.sha256(legacy_path.read_bytes()).hexdigest(),
                  'native_decode_checked':len(sys.argv)>2,'ceps_import_checked':False},sort_keys=True))
