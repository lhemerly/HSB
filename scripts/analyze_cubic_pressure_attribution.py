#!/usr/bin/env python3
"""Post-hoc pressure differences from separately observed final-step trials."""
import hashlib
import json
import math
import sys
from pathlib import Path

raw=Path(sys.argv[1]).read_bytes();d=json.loads(raw)
if not d['completed'] or [c['name'] for c in d['cases']]!=['pressure-1e-8','pressure-1e-9','pressure-1e-11']:raise ValueError('fixture')
cases=d['cases'];out=[]
for index,n in enumerate([4,8,16]):
    tight=cases[2]['series'][index];reference=tight['pressure']
    if tight['steps']!=n or len(reference)!=64:raise ValueError('level')
    for j,name in enumerate(['pressure-1e-8','pressure-1e-9']):
        lower=cases[j]['series'][index];alt=tight['same_input'][j]
        if lower['steps']!=n or alt['name']!=name or alt['shared_input']!=tight['step_records'][-1]['shared_input']:raise ValueError('same-input identity')
        if any(len(x)!=64 or not all(math.isfinite(y) for y in x) for x in [reference,lower['pressure'],alt['pressure']]):raise ValueError('pressure shape')
        full=[a-b for a,b in zip(reference,lower['pressure'])];local=[a-b for a,b in zip(reference,alt['pressure'])];history=[a-b for a,b in zip(alt['pressure'],lower['pressure'])]
        residual=max(abs(a-b-c) for a,b,c in zip(full,local,history))
        if residual>1e-15:raise ValueError('decomposition')
        norm=lambda values:math.sqrt(math.fsum(x*x for x in values))
        out.append({'steps':n,'comparison':name,'full_l2_pa':norm(full),'same_input_final_step_l2_pa':norm(local),'history_associated_l2_pa':norm(history),'decomposition_residual_pa':residual})
report={'schema':'heart-objective-midpoint-cubic-attribution-v1','trace_sha256':hashlib.sha256(raw).hexdigest(),'scope':'post-hoc difference decomposition; not unique causation','comparisons':out}
with Path(sys.argv[2]).open('x') as f:json.dump(report,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
