#!/usr/bin/env python3
"""Audit one isolated synthetic RCR outlet change and its native response."""
import hashlib
import json
import math
import re
import sys
from pathlib import Path
import audit_svoned_bifurcation_native as reference


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def source_tokens(path, new_table=None):
    rows=[]; skip=False
    for line in path.read_text().splitlines():
        words=line.split('#',1)[0].split()
        if not words:
            continue
        if skip:
            if words==['ENDDATATABLE']:
                skip=False
            continue
        if new_table and words==['DATATABLE',new_table,'LIST']:
            skip=True
            continue
        if new_table and words[:2]==['SEGMENT','seg1']:
            assert words[16]==new_table
            words[16]='RCR_VALS'
        rows.append(words)
    assert not skip
    return rows


def read_run(run, case_hash, solver_hash):
    receipt=json.loads((run/'execution.json').read_text())
    assert receipt['status']=='passed' and receipt['source_sha256']==case_hash==sha(run/'source.in')
    assert receipt['solver_sha256']==solver_hash
    assert receipt['solver_log_sha256']==sha(run/'solver.log')
    assert receipt['result']['csv_sha256']==sha(run/'results.csv')
    log=(run/'solver.log').read_text()
    assert 'Completed!' in log and not re.search(r'\berror:|warning|not converg',log,re.I)
    times=[float(t) for t in re.findall(r'Time\s*=\s*([0-9.eE+-]+)',log)]
    assert len(times)==2000 and all(abs(t-(i+1)*.001087) <= max((i+1)*.001087*5.1e-6,1e-12) for i,t in enumerate(times))
    fields={}
    for seg in range(3):
        record=receipt['result']['segments'][seg]
        assert record['segment']==f'seg{seg}'
        for field in ('pressure','flow','area'):
            path=run/f'results_bifurcation_RCR_seg{seg}_{field}.dat'
            assert sha(path)==record[f'{field}_sha256']
            rows=[[float(x) for x in line.split()] for line in path.read_text().splitlines()]
            assert len(rows)==11 and all(len(row)==201 and all(math.isfinite(v) for v in row) for row in rows)
            if field=='area':
                assert all(x>0 for row in rows for x in row)
            fields[field,seg]=rows
    junction=max(abs(fields['flow',0][-1][i]-fields['flow',1][0][i]-fields['flow',2][0][i]) for i in range(201))
    assert junction < 1e-4
    return fields,junction


def main(source, prepared, baseline, modified):
    assert sha(source)==reference.INPUT_HASH
    prep=json.loads((prepared/'outlet-preparation.json').read_text())
    config=json.loads((prepared/'config.json').read_text())
    assert prep['source_sha256']==sha(source)==sha(prepared/'source.in')
    assert prep['config_sha256']==sha(prepared/'config.json')
    assert prep['case_sha256']==sha(prepared/'case.in')
    assert prep['segment']==config['segment']=='seg1' and prep['change']['original']['table']=='RCR_VALS'
    assert prep['change']['original']['distal_pressure_implicit_zero'] is True
    table=prep['change']['new_table']
    assert source_tokens(source)==source_tokens(prepared/'case.in',table)
    text=(prepared/'case.in').read_text()
    body=text.split(f'DATATABLE {table} LIST\n',1)[1].split('ENDDATATABLE',1)[0]
    values=[float(line.split()[1]) for line in body.splitlines() if line.strip()]
    expected=[config['proximal_resistance']*config['resistance_case_units_per_input_unit'],
              config['compliance']*config['compliance_case_units_per_input_unit'],
              config['distal_resistance']*config['resistance_case_units_per_input_unit'],
              config['distal_pressure']*config['pressure_case_units_per_input_unit']+config['pressure_offset_case_units']]
    assert values==expected==[681.23,3.6664e-5,46519.5,0.0]
    solver_hash=json.loads((baseline/'execution.json').read_text())['solver_sha256']
    a,ja=read_run(baseline,sha(source),solver_hash)
    b,jb=read_run(modified,sha(prepared/'case.in'),solver_hash)
    upstream_checks={}
    for field,seg,node,op,expected_value in reference.EXPECTED:
        samples=a[field,seg][node][101:201]
        actual={'mean':sum(samples)/len(samples),'max':max(samples),'min':min(samples)}[op]
        upstream_checks[f'{field}-{seg}-{node}-{op}']=abs(actual-expected_value)<=max(1e-8,abs(expected_value)*1e-7)
    assert len(upstream_checks)==13 and all(upstream_checks.values())
    pulse=reference.table(source)
    inlet=max(abs(run['flow',0][0][i]-reference.wave(pulse,i*.01087)) for run in (a,b) for i in range(1,201))
    assert inlet<1e-4
    response={}
    for seg in (1,2):
        x=a['flow',seg][-1][101:201];y=b['flow',seg][-1][101:201]
        response[f'seg{seg}']={'baseline_mean_cm3_s':sum(x)/len(x),'modified_mean_cm3_s':sum(y)/len(y),
                               'max_difference_cm3_s':max(abs(m-n) for m,n in zip(x,y))}
    print(json.dumps({'status':'passed','upstream_assertions_passed':13,'baseline_junction_error_cm3_s':ja,
                      'modified_junction_error_cm3_s':jb,'max_inlet_error_cm3_s':inlet,
                      'final_cycle_outlet_flow_response':response,'solver_sha256':solver_hash,
                      'scope':'synthetic model perturbation; not independent physiological or clinical validation'},indent=2))


if __name__=='__main__':
    if len(sys.argv)!=5:
        raise SystemExit('usage: audit_svoned_outlet_demo.py SOURCE PREPARED BASELINE_RUN MODIFIED_RUN')
    main(*map(Path,sys.argv[1:]))
