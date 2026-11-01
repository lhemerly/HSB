"""Compare all saved displacement and velocity fields between two runs.

Usage: python3 scripts/compare_image_pressure_fields.py OLD_RUN NEW_RUN
Checks identities and matching case configuration. Requires NumPy; this is a
change measurement, not an accuracy or convergence test.
"""
import hashlib
import json
import sys
import xml.etree.ElementTree as ET
from pathlib import Path
import numpy as np
if len(sys.argv) != 3 or not __debug__:
    raise SystemExit(__doc__)
old, new = map(Path, sys.argv[1:])
sha = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
receipts = [json.loads((p/'run.json').read_text()) for p in (old, new)]
assert all(r['status'] == 'completed' for r in receipts)
for key in ('mesh_sha256','electrical_run_sha256','activation_sha256','config_sha256','nodes','tetrahedra','steps'):
    assert receipts[0][key] == receipts[1][key]
for directory, receipt in zip((old,new),receipts):
    assert sha(directory/'config.json') == receipt['config_sha256']
assert len(receipts[0]['frames']) == len(receipts[1]['frames'])
maxima = {'displacement_m': 0.0, 'velocity_m_s': 0.0}
for a,b in zip(*[r['frames'] for r in receipts]):
    assert a['step'] == b['step'] and a['time_s'] == b['time_s']
    pieces = []
    for directory, frame in zip((old,new), (a,b)):
        data = (directory/frame['file']).read_bytes()
        assert hashlib.sha256(data).hexdigest() == frame['sha256']
        pieces.append(ET.fromstring(data).find('./UnstructuredGrid/Piece'))
    for name in maxima:
        values = []
        for piece in pieces:
            element = piece.find('./PointData/DataArray[@Name="'+name+'"]')
            assert element is not None
            values.append(np.fromstring(element.text or '', sep=' ').reshape(-1,3))
        assert values[0].shape == values[1].shape == (receipts[0]['nodes'],3)
        assert np.isfinite(values).all()
        maxima[name] = max(maxima[name], float(np.linalg.norm(values[1]-values[0],axis=1).max()))
print(json.dumps({'old_receipt_sha256':sha(old/'run.json'),'new_receipt_sha256':sha(new/'run.json'),'frames':len(receipts[0]['frames']),'maximum_nodal_difference':maxima,'scope':'saved-field comparison only; not an accuracy or convergence test'},indent=2))
