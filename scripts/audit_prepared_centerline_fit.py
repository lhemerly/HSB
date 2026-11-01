"""Check the synthetic ASCII VTP centerline link in an image-derived fit.

Usage: python3 scripts/audit_prepared_centerline_fit.py LINE.vtp PREP_DIR FIT_DIR
This is a synthetic file/selection check, not an anatomy or clinical audit.
"""
import hashlib
import json
import math
from pathlib import Path
import sys
import xml.etree.ElementTree as ET
if len(sys.argv) != 4 or not __debug__:
    raise SystemExit(__doc__)
line, prep, fit = map(Path,sys.argv[1:])
sha = lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
geometry = json.loads((prep/'geometry.json').read_text())
setup = json.loads((prep/'setup.json').read_text())
report = json.loads((fit/'fit.json').read_text())
source = geometry['centerline_source']
assert setup['schema'] == 'heart-vessel-setup-v3' and geometry['schema'] == 'heart-vessel-preparation-v3'
assert geometry['setup_sha256'] == sha(prep/'setup.json')
assert source['sha256'] == sha(line) == report['prepared_input_provenance']['centerline_sha256_verified']
assert report['prepared_input_provenance']['centerline_selection_replayed'] is True
assert report['prepared_input_provenance']['centerline_source_asserted'] == source
assert report['prepared_input_provenance']['vessel_preparation_record_sha256'] == sha(prep/'geometry.json')
assert sha(fit/'input-provenance/vessel-geometry.json') == sha(prep/'geometry.json')
piece = ET.parse(line).getroot().find('./PolyData/Piece')
assert piece is not None
points_node = piece.find('./Points/DataArray')
connections = piece.find('./Lines/DataArray[@Name="connectivity"]')
offsets = piece.find('./Lines/DataArray[@Name="offsets"]')
assert all(e is not None and e.get('format') == 'ascii' for e in (points_node,connections,offsets))
raw = list(map(float,points_node.text.split()))
assert len(raw)%3 == 0 and all(map(math.isfinite,raw))
points = [raw[i:i+3] for i in range(0,len(raw),3)]
connectivity = list(map(int,connections.text.split()))
ends = list(map(int,offsets.text.split()))
line_index = setup['centerline_line_index']
start = ends[line_index-1] if line_index else 0
ids = connectivity[start:ends[line_index]]
assert all(0 <= i < len(points) for i in ids)
first,last,stride = (setup[k] for k in ('centerline_start_index','centerline_end_index','centerline_stride'))
assert 0 <= first < last < len(ids) and stride > 0
indices = list(range(first,last+1,stride))
if indices[-1] != last: indices.append(last)
scale = setup['centerline_scale_to_m']
selected = [[x*scale for x in points[ids[i]]] for i in indices]
assert source['line_index'] == line_index and source['line_point_count'] == len(ids)
assert source['selected_indices'] == indices and source['start_index'] == first and source['end_index_inclusive'] == last
assert source['stride'] == stride and source['scale_to_m'] == scale and source['end_always_included'] is True
assert len(selected) == len(source['selected_points_m'])
assert all(abs(a-b) <= 1e-15 for p,q in zip(selected,source['selected_points_m']) for a,b in zip(p,q))
assert len(selected) == 2
length = math.dist(*selected)
assert abs(sum(s['length_m'] for s in geometry['sections'])-length) <= 1e-14
print(json.dumps({'status':'passed','line_sha256':sha(line),'geometry_sha256':sha(prep/'geometry.json'),'fit_sha256':sha(fit/'fit.json'),'selected_indices':indices,'selected_points_m':selected,'length_m':length,'section_count':len(geometry['sections']),'scope':'synthetic ASCII line/selection and identity checks; no anatomy or clinical validation'},indent=2))
