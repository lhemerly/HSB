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
validation = w.get('validation')
if validation is None:
    assert not (root/'validation').exists()
    validation_count = 0
else:
    assert validation['config_sha256'] == sha(root/'validation/config.json')
    cfg = read(root/'validation/config.json')
    assert cfg['schema'] == 'heart-image-fit-validation-v1'
    channels = validation['channels']
    assert 1 <= len(channels) == len(cfg['channels']) <= 4
    forbidden = [f['observations_sha256']]+[v['sha256'] for v in f.get('additional_observation_files',[])]
    if w['inlet'] is not None:
        forbidden.append(read(root/'inlet/inlet-preparation.json')['waveform_sha256'])
    hashes = []
    for index,(item,configured) in enumerate(zip(channels,cfg['channels'])):
        name=f'channel-{index:03}'
        assert item['directory']==name and item['field']==configured['field']
        directory=root/'validation'/name
        assert item['comparison_sha256']==sha(directory/'comparison.json')
        report=read(directory/'comparison.json')
        assert report['schema']=='heart-observation-comparison-v1' and report['role_asserted']=='validation'
        assert report['run_receipt_sha256']==w['best_run_receipt_sha256']
        assert report['field']==configured['field'] and report['observation_provenance_asserted']==configured['provenance']
        assert report['time_unit_asserted']==configured['time_unit'] and report['value_unit_asserted']==configured['value_unit']
        assert report['transform_solver_to_observation']=={key:configured[key] for key in ('time_scale','time_offset','value_scale','value_offset')}
        assert item['observation_sha256']==sha(directory/'observations.csv')==report['observation_sha256']
        assert item['observation_sha256'] not in forbidden
        assert item['sample_count']==report['result']['sample_count']
        assert item['root_mean_square_error']==report['result']['root_mean_square_error']
        assert item['standardized_rmse']==report['result']['standardized_rmse']
        hashes.append(item['observation_sha256'])
    assert validation['duplicate_holdout_bytes']==(len(set(hashes))!=len(hashes))
    validation_count=len(channels)
print(json.dumps({'status':'passed','workflow_sha256':sha(root/'workflow.json'),'candidate_count':len(rows),'best_candidate':w['best_candidate'],'best_score':w['best_score'],'inlet_used':w['inlet'] is not None,'validation_channels':validation_count,'scope':'identity and recorded candidate/holdout summary checks only; no clinical validation'},indent=2))
