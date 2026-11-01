"""Independently audit the viewer's voxel-block tetrahedral approximation.

Usage: python3 audit_mask_to_volume.py SEGMENTATION_DIR MESH_DIR
Requires NumPy. Checks a raw LPS millimetre mask produced by hemo-viewer.
"""
import collections
import hashlib
import itertools
import json
import re
import sys
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

if len(sys.argv) != 3 or not __debug__:
    raise SystemExit('usage: audit_mask_to_volume.py SEGMENTATION MESH (without -O)')
seg, out = map(Path, sys.argv[1:])

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

assert (seg / 'segmentation.json').is_file() != (seg / 'import.json').is_file()
receipt_path = seg / ('segmentation.json' if (seg / 'segmentation.json').is_file() else 'import.json')
receipt = json.loads(receipt_path.read_text())
info = json.loads((out / 'mesh.json').read_text())
assert info['status'] == 'completed'
assert info['segmentation_receipt_sha256'] == sha(receipt_path)
assert info['mask_sha256'] == receipt['mask']['sha256'] == sha(seg / 'mask.nrrd')
assert info['source_content_set_sha256'] == receipt['input']['content_set_sha256']
assert info['mesh_sha256'] == sha(out / 'mesh.vtu')
header, payload = (seg / 'mask.nrrd').read_bytes().split(b'\n\n', 1)
lines = header.decode().splitlines()
fields = dict(line.split(':', 1) for line in lines[1:] if line and not line.startswith('#'))
fields = {k: v.strip() for k, v in fields.items()}
assert fields['type'] == 'uchar' and fields['encoding'] == 'raw'
assert fields['space'] == 'left-posterior-superior' and fields['space units'] == '"mm" "mm" "mm"'
dims = tuple(map(int, fields['sizes'].split()))
assert list(dims) == info['mask_dimensions']
# Avoid relying on parser or NumPy storage conventions: NRRD axis 0 varies fastest.
assert len(payload) == dims[0] * dims[1] * dims[2]
mask = np.frombuffer(payload, dtype=np.uint8).reshape(dims[2], dims[1], dims[0])
assert ((mask == 0) | (mask == 1)).all()
assert int(mask.sum()) == receipt['selected_voxels'] == info['original_selected_voxels']
def vector(s):
    return np.array([float(x) for x in s.strip('()').split(',')]) * .001
axes = np.array([vector(v) for v in re.findall(r'\([^)]*\)', fields['space directions'])])
origin = vector(fields['space origin'])
assert axes.shape == (3, 3) and np.allclose(axes, info['mask_axes_lps_m'], rtol=0, atol=1e-14)
assert np.allclose(origin, info['mask_origin_lps_m'], rtol=0, atol=1e-14)
stride = int(info['stride'])
assert 1 <= stride <= 8 and all(d % stride == 0 for d in dims)
blocks = set()
for z in range(dims[2] // stride):
    for y in range(dims[1] // stride):
        for x in range(dims[0] // stride):
            if 2 * int(mask[z*stride:(z+1)*stride, y*stride:(y+1)*stride, x*stride:(x+1)*stride].sum()) >= stride**3:
                blocks.add((x,y,z))
assert len(blocks) == info['retained_blocks']
piece = ET.parse(out / 'mesh.vtu').getroot().find('./UnstructuredGrid/Piece')
def arr(path, dtype=float):
    element = piece.find(path); assert element is not None
    return np.fromstring(element.text or '', sep=' ', dtype=dtype)
points = arr('./Points/DataArray').reshape(-1, 3)
cells = arr('./Cells/DataArray[@Name="connectivity"]', int).reshape(-1, 4)
offsets = arr('./Cells/DataArray[@Name="offsets"]', int)
types = arr('./Cells/DataArray[@Name="types"]', int)
labels = arr('./CellData/DataArray[@Name="mask_block_ijk"]', int).reshape(-1, 3)
assert len(points) == info['vertices'] and len(cells) == len(labels) == info['tetrahedra'] == len(blocks) * 6
assert np.allclose(points.min(axis=0), info['bounds_min_lps_m'], rtol=0, atol=1e-14)
assert np.allclose(points.max(axis=0), info['bounds_max_lps_m'], rtol=0, atol=1e-14)
assert np.array_equal(offsets, np.arange(1, len(cells)+1) * 4) and np.all(types == 10)
assert (cells >= 0).all() and (cells < len(points)).all()
# Invert the physical affine to independently recover each integer block-grid corner.
coords = ((points - origin) @ np.linalg.inv(axes))
grid = (coords + .5) / stride
corners = np.rint(grid).astype(np.int64)
assert np.max(np.abs(grid - corners)) < 1e-9
assert len(set(map(tuple, corners))) == len(corners)
expected = collections.Counter()
for block in blocks:
    for perm in itertools.permutations(range(3)):
        a = np.zeros(3, dtype=int); a[perm[0]] = 1
        b = a.copy(); b[perm[1]] = 1
        vertex_set = tuple(sorted((tuple(block), tuple(np.array(block)+a), tuple(np.array(block)+b), tuple(np.array(block)+1))))
        expected[(block, vertex_set)] += 1
actual = collections.Counter()
faces = collections.Counter()
for cell, label in zip(cells, labels):
    actual[(tuple(label), tuple(sorted(tuple(corners[i]) for i in cell)))] += 1
    for face in itertools.combinations(sorted(map(int, cell)), 3):
        faces[face] += 1
assert actual == expected
assert all(count in (1,2) for count in faces.values())
assert sum(count == 1 for count in faces.values()) == info['boundary_faces']
B = np.transpose(points[cells[:,1:]] - points[cells[:,0,None]], (0,2,1))
det = np.linalg.det(B)
assert np.isfinite(det).all() and (det > 0).all()
tet_volume = float(det.sum() / 6)
voxel_volume = abs(float(np.linalg.det(axes)))
original_volume = int(mask.sum()) * voxel_volume
block_volume = len(blocks) * stride**3 * voxel_volume
assert np.isclose(tet_volume, block_volume, rtol=1e-12, atol=0)
assert np.isclose(tet_volume, info['tetrahedral_volume_m3'], rtol=1e-12, atol=0)
assert np.isclose(original_volume, info['original_foreground_volume_m3'], rtol=1e-12, atol=0)
assert np.isclose(block_volume, info['block_foreground_volume_m3'], rtol=1e-12, atol=0)
assert np.isclose((block_volume-original_volume)/original_volume, info['block_volume_change_fraction'], rtol=1e-12, atol=1e-15)
print('original voxels:', int(mask.sum()), 'retained blocks:', len(blocks), 'nodes:', len(points), 'tetrahedra:', len(cells))
print('original volume m^3:', original_volume, 'block/tetra volume m^3:', block_volume, tet_volume)
print('block volume change fraction:', (block_volume-original_volume)/original_volume)
print('independent mask-to-volume checks passed')
