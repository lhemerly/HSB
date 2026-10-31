#!/usr/bin/env python3
"""Recheck the saved wavefront reference using the separate endpoint solver."""
import hashlib
import json
import sys
from pathlib import Path
import audit_pressure_channel_circulation_wavefront as independent

ROOT=Path(__file__).resolve().parents[1]
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def main():
    if len(sys.argv)!=2:raise ValueError('usage: reference_sparse_multiscale.py NEW_OUTPUT')
    output=Path(sys.argv[1]);refpath=ROOT/'docs/evidence/pressure-channel-circulation-wavefront-reference.json';auditpath=ROOT/'docs/evidence/pressure-channel-circulation-wavefront-reference-audit.json'
    ref=json.loads(refpath.read_text());old=json.loads(auditpath.read_text())
    if not ref['passed'] or not old['passed'] or sha(refpath)!=old['reference_sha256']:raise ValueError('saved reference/audit')
    for name,digest in ref['source_sha256'].items():
        path=ROOT/name
        if not path.is_file() or sha(path)!=digest:raise ValueError('reference source '+name)
    if sha(ROOT/'scripts/audit_pressure_channel_circulation_wavefront.py')!=old['audit_sha256']:raise ValueError('saved audit source')
    cases=[]
    for case in ref['cases']:
        n=case['n'];ps=case['pressure_scale_pa'];maximum=0.
        for row in case['samples']:
            at=independent.inverse(n,row['time_s']);mid=independent.inverse(n,row['midpoint_s'])
            maximum=max(maximum,abs(at[0]+.3-row['pressure_pa'][0])/ps,abs(at[1]+.3-row['pressure_pa'][1])/ps,
                        abs(mid[2]-row['channel_flow_m3_s'])/1e-7,abs(at[3]-row['vessel_outward_flow_m3_s'][0])/1e-7,
                        abs(at[4]-row['vessel_outward_flow_m3_s'][1])/1e-7)
        cases.append({'n':n,'steps':case['steps'],'max_normalized_difference':float(maximum),'passed':bool(case['passed'] and maximum<=1e-6)})
        print(f'reference {n}/{case["steps"]}: {maximum:.3g}',flush=True)
    expected={(12,123),(24,492),(24,984),(24,1968)}
    result={'schema':'sparse-multiscale-reference-check-v1','passed':{(x['n'],x['steps']) for x in cases}==expected and all(x['passed'] for x in cases),
            'reference_sha256':sha(refpath),'historical_audit_sha256':sha(auditpath),'recheck_script_sha256':sha(Path(__file__)),'cases':cases,
            'limitations':'Rechecks saved phase values using the prior separately assembled endpoint inversion; archived original input arrays remain unavailable. Linear synthetic reference only.'}
    with output.open('x') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    if not result['passed']:raise SystemExit(1)
if __name__=='__main__':main()
