#!/usr/bin/env python3
"""Audit synthetic inlet preparation and its application by the pinned solver."""
import bisect
import csv
import hashlib
import json
import math
import re
import sys
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def tokens_except_table(path, name):
    rows=[]; inside=False
    for line in path.read_text().splitlines():
        words=line.split('#',1)[0].split()
        if not words:
            continue
        if inside:
            if words == ['ENDDATATABLE']:
                inside=False
                rows.append(words)
            continue
        rows.append(words)
        if len(words)==3 and words[:2]==['DATATABLE',name]:
            inside=True
    assert not inside
    return rows


def main(prepared, run, comparison):
    report=json.loads((prepared/'inlet-preparation.json').read_text())
    config=json.loads((prepared/'config.json').read_text())
    receipt=json.loads((run/'execution.json').read_text())
    comp=json.loads((comparison/'comparison.json').read_text())
    assert report['table']=='PULS_FLOW' and report['sample_count']==5
    assert sha(prepared/'source.in')==report['source_sha256']
    assert sha(prepared/'waveform.csv')==report['waveform_sha256']==sha(comparison/'observations.csv')==comp['observation_sha256']
    assert sha(prepared/'config.json')==report['config_sha256']
    assert sha(prepared/'case.in')==report['case_sha256']==receipt['source_sha256']==sha(run/'source.in')==comp['run_source_sha256']
    assert sha(run/'execution.json')==comp['run_receipt_sha256']
    assert sha(run/'results.csv')==receipt['result']['csv_sha256']==comp['run_output_sha256']
    assert sha(run/'solver.log')==receipt['solver_log_sha256']==comp['run_log_sha256']
    assert tokens_except_table(prepared/'source.in','PULS_FLOW')==tokens_except_table(prepared/'case.in','PULS_FLOW')
    assert config['periodicity']=='repeat' and config['time_case_units_per_data_unit']==.001
    assert config['time_offset_case_units']==0 and config['flow_case_units_per_data_unit']==1 and config['flow_offset_case_units']==0
    with (prepared/'waveform.csv').open(newline='') as f:
        source=[(float(row['time'])*.001,float(row['value'])) for row in csv.DictReader(f)]
    assert source==[(0.,10.),(.25,30.),(.5,10.),(.75,-5.),(1.,10.)]
    body=(prepared/'case.in').read_text().split('DATATABLE PULS_FLOW LIST\n',1)[1].split('ENDDATATABLE',1)[0]
    assert [tuple(map(float,line.split())) for line in body.splitlines() if line.strip()]==source
    assert receipt['status']=='passed' and comp['role_asserted']=='calibration' and comp['log_checked_steps']==2000
    log=(run/'solver.log').read_text()
    assert 'Completed!' in log and not re.search(r'\berror:|warning|not converg',log,re.I)
    times=[float(t) for t in re.findall(r'Time\s*=\s*([0-9.eE+-]+)',log)]
    assert len(times)==2000 and all(abs(t-(i+1)*.001087) <= max((i+1)*.001087*5.1e-6,1e-12) for i,t in enumerate(times))
    raw=[[float(x) for x in line.split()] for line in (run/'results_bifurcation_RCR_seg0_flow.dat').read_text().splitlines()]
    assert len(raw)==11 and all(len(row)==201 and all(math.isfinite(v) for v in row) for row in raw)
    assert raw[0][0]==0.0 and source[0][1]==10.0
    interval=.01087
    def wave(t):
        t=t%1.0
        hi=bisect.bisect_right([v[0] for v in source],t)
        a,b=source[hi-1],source[hi]
        return a[1]+(b[1]-a[1])*(t-a[0])/(b[0]-a[0])
    max_inlet_error=max(abs(raw[0][i]-wave(i*interval)) for i in range(1,201))
    assert max_inlet_error < 1e-6
    pairs=comp['result']['pairs']
    assert len(pairs)==5 and pairs[0]['prediction']==0 and pairs[0]['residual']==-10
    errors=[]
    for (t,q),pair in zip(source,pairs):
        index=t/interval
        lo=int(index); alpha=index-lo
        pred=(1-alpha)*raw[0][lo]+alpha*raw[0][lo+1] if alpha else raw[0][lo]
        assert abs(pair['time']-t*1000)<1e-9 and pair['observed']==q
        assert abs(pair['prediction']-pred)<1e-10 and abs(pair['residual']-(pred-q))<1e-10
        errors.append(pred-q)
    rms=math.sqrt(sum(e*e for e in errors)/len(errors))
    assert abs(comp['result']['root_mean_square_error']-rms)<1e-10
    print(json.dumps({'status':'passed','saved_inlet_samples_checked':200,'max_inlet_flow_error_cm3_s':max_inlet_error,
                      'initial_flow':raw[0][0],'initial_waveform_flow':source[0][1],'comparison_rmse_including_initial':rms,
                      'scope':'synthetic prescribed boundary; not independent physiological or clinical validation'},indent=2))


if __name__=='__main__':
    if len(sys.argv)!=4:
        raise SystemExit('usage: audit_svoned_inlet_demo.py PREPARED RUN COMPARISON')
    main(*map(Path,sys.argv[1:]))
