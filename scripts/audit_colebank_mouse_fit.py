#!/usr/bin/env python3
"""Independently replay all grid scores and evaluate the selected mouse model."""
import argparse
import bisect
import csv
import hashlib
import json
import math
from pathlib import Path

PERIOD=.11
CHANNELS={'plv':('pressure:left_ventricle:aortic',10.,'mmHg'),'pao':('pressure:aortic:aorta',10.,'mmHg'),'vlv':('Vc:left_ventricle',5.,'uL')}

def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def load_data(path, expected_weight):
    with path.open(newline='') as f: rows=list(csv.DictReader(f))
    if len(rows)!=49: raise ValueError('unexpected observation count')
    values=[]
    for i,row in enumerate(rows):
        t,value,stddev=map(float,(row['time'],row['value'],row['stddev']))
        if abs(t-i*PERIOD/49)>1e-12 or stddev!=expected_weight or not math.isfinite(value): raise ValueError('invalid observation')
        values.append(value)
    return values

def load_output(path):
    streams={field:([],[]) for field,_,_ in CHANNELS.values()}
    with path.open(newline='') as f:
        for row in csv.DictReader(f):
            if row['name'] in streams:
                t=float(row['time'])
                if t < 29*PERIOD-1e-10: continue
                times,values=streams[row['name']]
                v=float(row['y'])
                if not math.isfinite(v) or (times and t<=times[-1]): raise ValueError('invalid solver output')
                times.append(t);values.append(v)
    if any(len(t)!=401 for t,_ in streams.values()): raise ValueError('unexpected final cycle length')
    return streams

def interp(times,values,t):
    j=bisect.bisect_left(times,t)
    if j==0:
        if abs(times[0]-t)>1e-9: raise ValueError('time out of range')
        return values[0]
    if j==len(times): raise ValueError('time out of range')
    a,b=times[j-1:j+1]
    return values[j-1]+(values[j]-values[j-1])*(t-a)/(b-a)

def metrics(streams,observations):
    details={}; standardized=[]
    for name,(field,scale,unit) in CHANNELS.items():
        times,values=streams[field]
        predictions=[interp(times,values,29*PERIOD+i*PERIOD/49) for i in range(49)]
        residuals=[p-m for p,m in zip(predictions,observations[name])]
        standardized.extend(x/scale for x in residuals)
        details[name]={'unit':unit,'rmse':math.sqrt(sum(x*x for x in residuals)/49),'bias':sum(residuals)/49}
    return {'pooled_weighted_rmse':math.sqrt(sum(x*x for x in standardized)/len(standardized)),'channels':details}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ['prepared','fit','output']: p.add_argument(name,type=Path)
    a=p.parse_args()
    if a.output.exists(): raise ValueError('output exists')
    fit=json.loads((a.fit/'fit.json').read_text()); config=json.loads((a.prepared/'fit.json').read_text())
    base=json.loads((a.fit/'source.json').read_text())
    if fit['status']!='completed' or len(fit['candidate_results'])!=25 or sha(a.fit/'source.json')!=fit['source_sha256'] or sha(a.prepared/'fit.json')!=fit['config_sha256']:
        raise ValueError('incomplete or mismatched fit')
    training={}; evaluation={}
    for index,(name,(_,weight,_)) in enumerate(CHANNELS.items()):
        source=a.prepared/f'training-{name}.csv'; held=a.prepared/f'evaluation-{name}.csv'
        snapshot=a.fit/('observations.csv' if index==0 else f'observations-{index:03}.csv')
        if sha(source)!=sha(snapshot) or sha(source)==sha(held): raise ValueError('training/evaluation identity mismatch')
        training[name]=load_data(source,weight);evaluation[name]=load_data(held,weight)
    scores=[]; selected={}; maximum_delta=0
    for index,record in enumerate(fit['candidate_results']):
        if record['candidate_index']!=index: raise ValueError('candidate order mismatch')
        directory=a.fit/f'candidate-{index:03}'
        receipt=json.loads((directory/'execution.json').read_text())
        case=json.loads((directory/'case.json').read_text())
        expected=json.loads(json.dumps(base)); expected['chambers'][0]['values']['Epass']=config['candidates'][index//5]; expected['boundary_conditions'][1]['bc_values']['R']=config['second_parameter']['candidates'][index%5]
        if case!=expected or receipt['exit_code']!=0 or receipt['solver_sha256']!=fit['solver_sha256'] or sha(directory/'case.json')!=receipt['case_sha256'] or sha(directory/'output.csv')!=receipt['result']['csv_sha256'] or sha(directory/'execution.json')!=record['run_receipt_sha256']:
            raise ValueError('candidate case or receipt mismatch')
        streams=load_output(directory/'output.csv')
        train=metrics(streams,training); scores.append(train['pooled_weighted_rmse'])
        delta=abs(scores[-1]-record['score']); maximum_delta=max(maximum_delta,delta)
        if delta>1e-9: raise ValueError('pooled score mismatch')
        if index in (12,fit['best_index']): selected[str(index)]={'training':train,'evaluation':metrics(streams,evaluation)}
    if min(range(25),key=scores.__getitem__)!=fit['best_index'] or abs(min(scores)-fit['best_score'])>1e-9:
        raise ValueError('best candidate mismatch')
    expected_near=[i for i,score in enumerate(scores) if score <= min(scores)+config['near_best_score_delta']]
    if expected_near!=fit['near_best']['candidate_indices']: raise ValueError('score band mismatch')
    result={'status':'computed','scope':'exploratory finite grid; previously inspected same-animal evaluation cycles; nonclinical','fit_receipt_sha256':sha(a.fit/'fit.json'),'source_sha256':fit['source_sha256'],'solver_sha256':fit['solver_sha256'],'candidate_count':25,'baseline_index':12,'best_index':fit['best_index'],'best_Epass':fit['best_value'],'best_arterial_R':fit['best_second_value'],'near_best_indices':expected_near,'maximum_score_replay_difference':maximum_delta,'selected':selected}
    a.output.write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__': main()
