"""Check identities and candidate summaries in a completed image-fit workflow.

Usage: python3 scripts/audit_image_fit_workflow.py WORKFLOW_DIR
This is an artifact audit, not anatomical, solver, fit-quality or clinical validation.
"""
import hashlib
import json
import math
from pathlib import Path
import sys
if len(sys.argv) != 2 or not __debug__:
    raise SystemExit(__doc__)
root = Path(sys.argv[1])
sha = lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
read = lambda p:json.loads(p.read_text())
w = read(root/'workflow.json')
g = read(root/'vessel/geometry.json')
f = read(root/'fit/fit.json')
assert w['schema']=='heart-image-fit-workflow-v1' and w['status']=='completed'
assert not (root/'workflow-failure.json').exists()
assert w['geometry_sha256']==sha(root/'vessel/geometry.json')==f['prepared_input_provenance']['vessel_preparation_record_sha256']
assert w['prepared_case_sha256']==sha(root/'vessel/case.json')==g['prepared_case_sha256']==f['prepared_input_provenance']['prepared_case_sha256']
assert w['fit_sha256']==sha(root/'fit/fit.json') and w['solver_sha256']==f['solver_sha256']
assert w['prepared_input_provenance']==f['prepared_input_provenance']
if w['inlet'] is None:
    assert f['source_sha256']==w['prepared_case_sha256'] and not (root/'inlet').exists()
else:
    inlet=read(root/'inlet/inlet-preparation.json')
    assert w['inlet']['preparation_sha256']==sha(root/'inlet/inlet-preparation.json')==f['inlet_input_provenance']['inlet_preparation_sha256']
    assert w['inlet']['case_sha256']==sha(root/'inlet/case.json')==inlet['case_sha256']==f['source_sha256']
    assert inlet['source_sha256']==w['prepared_case_sha256']
rows=f['candidate_results']
assert 1<=len(rows)<=25 and len(rows)==w['candidate_count']
for index,row in enumerate(rows):
    name=f'candidate-{index:03}'
    assert row['candidate_index']==index and row['directory']==name and math.isfinite(row['score'])
    candidate=root/'fit'/name
    assert sha(candidate/'execution.json')==row['run_receipt_sha256']
    assert sha(candidate/'fit-comparison.json')==row['comparison_sha256']
    execution=read(candidate/'execution.json')
    assert execution['status']=='passed' and execution['solver_sha256']==w['solver_sha256']
    assert sha(candidate/'case.json')==execution['case_sha256']
    assert sha(candidate/'output.csv')==execution['result']['csv_sha256']
best=f['best_index']
assert 0<=best<len(rows) and w['best_candidate']==f'candidate-{best:03}'
assert rows[best]['score']==f['best_score']==w['best_score']==min(row['score'] for row in rows)
assert w['best_run_receipt_sha256']==rows[best]['run_receipt_sha256']
assert w['best_comparison_sha256']==rows[best]['comparison_sha256']
assert w['best_value']==f['best_value'] and w['best_second_value']==f.get('best_second_value')
print(json.dumps({'status':'passed','workflow_sha256':sha(root/'workflow.json'),'candidate_count':len(rows),'best_candidate':w['best_candidate'],'best_score':w['best_score'],'inlet_used':w['inlet'] is not None,'scope':'identity and recorded candidate-score checks only; no clinical validation'},indent=2))
