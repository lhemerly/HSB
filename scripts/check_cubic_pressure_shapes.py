#!/usr/bin/env python3
"""Supplement the frozen auditor with explicit endpoint shape checks."""
import json
import sys
from pathlib import Path

data=json.loads(Path(sys.argv[1]).read_bytes())
if not data['completed']:raise SystemExit('incomplete experiment')
expected={'velocity':(343,3),'pressure':(64,),'displacement':(27,3),'solid_velocity':(27,3)}
count=0
for case in data['cases']:
    for row in case['series']:
        for alt in row['same_input']:
            last=row['step_records'][-1]
            if alt['time_start_s']!=last['time_start_s'] or alt['dt_s']!=last['dt_s']:raise ValueError('same-input time')
        for field,shape in expected.items():
            for value in [row[field],*(alt[field] for alt in row['same_input'])]:
                if len(value)!=shape[0] or (len(shape)==2 and any(len(x)!=shape[1] for x in value)):raise ValueError('endpoint shape')
                count+=1
print(f'checked {count} endpoint and same-input field shapes')
