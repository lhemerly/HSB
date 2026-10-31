#!/usr/bin/env python3
"""Reconcile source, process, guards and scientific results, then repeat the audit."""
import json,sys
from pathlib import Path
from sparse_reservoir_limited import run,sha
ROOT=Path(__file__).resolve().parents[1]
def main():
    root=Path(sys.argv[1]).resolve();guards=Path(sys.argv[2]).resolve();out=Path(sys.argv[3]).resolve();out.mkdir();rec=json.loads((root/'run.json').read_text())
    assert rec['schema']=='inertial-network-reference-run-v1' and rec['status']=='completed' and rec['source_integrity']
    for name,h in rec['source_sha256'].items():
        p=Path(name);assert not p.is_absolute() and '..' not in p.parts and sha(ROOT/p)==sha(root/'sources'/p)==h,name
    assert sha(root/'binary')==rec['binary_sha256']
    for name,h in rec['inputs'].items():assert sha(root/name)==h
    prior=json.loads((root/'baseline-verification.json').read_text());assert prior['status']=='passed' and prior['cases']['case-24']==sha(root/'baseline-case.json')
    assert json.loads((root/'failed-reference.process.json').read_text())['exit_code']!=0 and json.loads((root/'failed-audit.process.json').read_text())['exit_code']!=0
    expected={'case-16','case-32','case-64','case-128'};assert set(rec['case_sha256'])==expected and set(rec['processes'])==expected|{'reference','audit'}
    for tag,row in rec['processes'].items():
        assert row==json.loads((root/f'{tag}.process.json').read_text()) and row['exit_code']==0 and row['stop_reason'] is None
        assert row['wall_seconds']<=120 and row['peak_rss_kib']<=2*1024*1024 and row['output_bytes']<=256*1024*1024
        for stream in ('stdout','stderr'):assert sha(root/f'{tag}.{stream}')==row[f'{stream}_sha256']
    for tag,h in rec['case_sha256'].items():assert sha(root/tag/'case.json')==h
    assert sha(root/'reference.json')==rec['reference_sha256'] and sha(root/'audit.json')==rec['audit_sha256']
    audit=json.loads((root/'audit.json').read_text());reference=json.loads((root/'reference.json').read_text());assert audit['audit_integrity']=='passed' and audit['scientific_status']==rec['scientific_status'] and reference['status']=='qualified'
    g=json.loads((guards/'guards.json').read_text());assert g['status']=='passed' and g['audit_script_sha256']==rec['source_sha256']['scripts/audit_inertial_network_reference.py'] and g['source_audit_sha256']==sha(root/'audit.json') and len(g['cases'])==4
    for tag,entry in g['cases'].items():
        row=json.loads((guards/f'{tag}.process.json').read_text());assert row['exit_code']!=0 and row['stop_reason'] is None and not entry['output_created'] and row['stderr_sha256']==entry['stderr_sha256']==sha(guards/f'{tag}.stderr')
    row=run(out,'audit-repeat',[sys.executable,str(ROOT/'scripts/audit_inertial_network_reference.py'),str(root),str(out/'audit.json')]);assert row['exit_code']==0 and row['stop_reason'] is None and sha(out/'audit.json')==sha(root/'audit.json')
    cases=audit['cases'];margin=cases[2]['maximum_port_flow_error']-cases[3]['maximum_port_flow_error'];reference_difference=reference['spatial_differences'][-1]['port_flow'];travel=.01/reference['wave_speed_m_s']
    result={'schema':'inertial-network-reference-verification-v1','status':'passed','scientific_status':rec['scientific_status'],'run_sha256':sha(root/'run.json'),'cases':rec['case_sha256'],'reference_sha256':rec['reference_sha256'],'audit_sha256':rec['audit_sha256'],'guards_sha256':sha(guards/'guards.json'),'guard_script_sha256':sha(ROOT/'scripts/test_audit_inertial_network_reference.py'),'verifier_sha256':sha(Path(__file__)),'fine_flow_trend_margin':margin,'last_reference_spatial_difference':reference_difference,'one_way_travel_s':travel,'limitations':'Selected sources are not full dependency closure; reference is linearized and does not independently re-integrate nonlinear vessel stages. Horizon is shorter than wave travel; no anatomical or clinical validation.'}
    with (out/'verification.json').open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps(result),flush=True)
if __name__=='__main__':main()
