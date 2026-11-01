"""Reconstruct final passive energy from saved binary64 fields at decimal precision.

Usage: python3 scripts/check_image_pressure_energy_decimal.py MESH.vtu DYNAMICS_DIR
Research-only diagnostic; not a dynamics validation. Requires NumPy.
"""
import csv
from decimal import Decimal, localcontext
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np

if np.finfo(np.longdouble).nmant < 63:
    raise SystemExit('comparison requires an extended-precision NumPy longdouble')
if len(sys.argv) != 3 or not __debug__:
    raise SystemExit(__doc__)
source, run = map(Path, sys.argv[1:])
sha = lambda path: hashlib.sha256(path.read_bytes()).hexdigest()
receipt = json.loads((run / 'run.json').read_text())
cfg = json.loads((run / 'config.json').read_text())
assert receipt['status'] == 'completed' and sha(source) == receipt['mesh_sha256']
assert sha(run / 'config.json') == receipt['config_sha256']
assert sha(run / 'diagnostics.csv') == receipt['diagnostics_sha256']
frame = receipt['frames'][-1]
assert frame['step'] == cfg['steps'] and frame['file'] == f"frames/frame-{len(receipt['frames']) - 1:03}.vtu"
assert sha(run / frame['file']) == frame['sha256']

def data(piece, path, dtype=float):
    el = piece.find(path)
    assert el is not None
    return np.fromstring(el.text or '', sep=' ', dtype=dtype)

piece = ET.parse(source).getroot().find('./UnstructuredGrid/Piece')
frame_piece = ET.parse(run / frame['file']).getroot().find('./UnstructuredGrid/Piece')
x = data(piece, './Points/DataArray').reshape(-1, 3)
cells = data(piece, './Cells/DataArray[@Name="connectivity"]', int).reshape(-1, 4)
u = data(frame_piece, './PointData/DataArray[@Name="displacement_m"]').reshape(-1, 3)
assert np.array_equal(x, data(frame_piece, './Points/DataArray').reshape(-1, 3))
assert np.array_equal(cells, data(frame_piece, './Cells/DataArray[@Name="connectivity"]', int).reshape(-1, 4))
assert np.isfinite(x).all() and np.isfinite(u).all() and len(cells) == receipt['tetrahedra']
assert (cells >= 0).all() and (cells < len(x)).all()
E, nu = cfg['young_modulus_pa'], cfg['poisson_ratio']
mu, bulk = E / (2 * (1 + nu)), E / (3 * (1 - 2 * nu))
D = Decimal.from_float

def determinant(a):
    return a[0][0] * (a[1][1]*a[2][2] - a[1][2]*a[2][1]) - a[0][1] * (a[1][0]*a[2][2] - a[1][2]*a[2][0]) + a[0][2] * (a[1][0]*a[2][1] - a[1][1]*a[2][0])

def inverse(a, det):
    return [[(a[(j+1)%3][(i+1)%3]*a[(j+2)%3][(i+2)%3] - a[(j+1)%3][(i+2)%3]*a[(j+2)%3][(i+1)%3]) / det for j in range(3)] for i in range(3)]

def density(F, mu, bulk):
    J = determinant(F)
    assert J > 0
    invariant = sum(z*z for row in F for z in row)
    log_j = J.ln()
    iso = ((-Decimal(2) / 3 * log_j).exp() * invariant - 3)
    assert iso >= Decimal('-1e-30')
    return mu / 2 * max(iso, Decimal(0)) + bulk * (J - 1 - log_j)

def calculate(precision):
    with localcontext() as ctx:
        ctx.prec = precision
        md, bd = D(mu), D(bulk)
        shear = Decimal('0.0000001')
        test = density([[Decimal(1), shear, Decimal(0)], [Decimal(0), Decimal(1), Decimal(0)], [Decimal(0), Decimal(0), Decimal(1)]], md, bd)
        assert abs(test - md * shear * shear / 2) < Decimal('1e-30')
        xd = [[D(float(z)) for z in p] for p in x]
        ud = [[D(float(z)) for z in p] for p in u]
        total = Decimal(0)
        for cell in cells:
            ids = list(map(int, cell))
            B = [[xd[ids[j+1]][i] - xd[ids[0]][i] for j in range(3)] for i in range(3)]
            det = determinant(B)
            assert det > 0
            inv = inverse(B, det)
            du = [[ud[ids[j+1]][i] - ud[ids[0]][i] for j in range(3)] for i in range(3)]
            F = [[Decimal(int(i == j)) + sum(du[i][k] * inv[k][j] for k in range(3)) for j in range(3)] for i in range(3)]
            total += det / 6 * density(F, md, bd)
        return +total

a, b = calculate(40), calculate(60)
assert abs(a-b) < Decimal('1e-30'), (a, b)
ld = np.longdouble
xl = x.astype(ld)
B = np.transpose(xl[cells[:,1:]] - xl[cells[:,0,None]], (0,2,1))
det = np.einsum('ni,ni->n', B[:,:,0], np.cross(B[:,:,1], B[:,:,2]))
inv = np.stack((np.cross(B[:,:,1], B[:,:,2]), np.cross(B[:,:,2], B[:,:,0]), np.cross(B[:,:,0], B[:,:,1])), axis=1) / det[:,None,None]
ul = u.astype(ld)
F = np.eye(3,dtype=ld) + np.einsum('nij,njk->nik', np.transpose(ul[cells[:,1:]] - ul[cells[:,0,None]], (0,2,1)), inv)
J = np.einsum('ni,ni->n', F[:,0,:], np.cross(F[:,1,:], F[:,2,:]))
I = (F*F).sum(axis=(1,2))
longdouble = np.sum(np.abs(det)/6 * (ld('.5')*ld(mu)*np.maximum(np.exp(-ld(2)/3*np.log(J))*I-3,0) + ld(bulk)*((J-1)-np.log1p(J-1))))
with (run / 'diagnostics.csv').open(newline='') as f:
    rows = list(csv.DictReader(f))
logged = D(float(rows[-1]['passive_strain_energy_j']))
print(json.dumps({'mesh_sha256': sha(source), 'run_sha256': sha(run/'run.json'), 'final_frame_sha256': frame['sha256'], 'cells': len(cells), 'decimal_40_j': str(a), 'decimal_60_j': str(b), 'decimal_difference_j': str(a-b), 'numpy_longdouble_j': str(longdouble), 'solver_logged_j': str(logged), 'longdouble_minus_decimal_j': str(Decimal(str(longdouble))-b), 'solver_minus_decimal_j': str(logged-b), 'decimal_digits_agreement_gate_j': '1e-30', 'scope': 'final-frame passive energy reconstruction only, synthetic research; not clinical or dynamics validation'}, indent=2))
