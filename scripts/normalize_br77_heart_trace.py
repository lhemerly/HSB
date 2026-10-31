#!/usr/bin/env python3
"""Write a Heart fixture's voltage subset in the numeric comparator format.

This is a Heart-to-Heart utility; it does not normalize CEPS output or verify
external solver identity. Output must not already exist.
"""
import csv
import json
import os
from pathlib import Path
import sys
import tempfile

run=Path(sys.argv[1]);out=Path(sys.argv[2])
if (run/'run.json').stat().st_size>65536: raise SystemExit('manifest size limit')
manifest=json.loads((run/'run.json').read_text())
if manifest.get('schema')!='heart-br77-slab-traces-v1' or manifest.get('status')!='completed':
    raise SystemExit('incomplete or invalid Heart run')
source=run/'trace.csv'
if source.stat().st_size>32*1024*1024: raise SystemExit('trace file size limit')
csv.field_size_limit(4096)
headers=['probe_id','x_m','y_m','z_m','time_ms','voltage_mv']
source_headers=['probe_id','node_id','x_m','y_m','z_m','time_ms','voltage_mv','m','h','j','calcium','d','f','x1']
with tempfile.NamedTemporaryFile(mode='w',newline='',dir=out.parent,delete=False) as target:
    temporary=Path(target.name)
    try:
        with source.open(newline='') as f:
            reader=csv.DictReader(f)
            if reader.fieldnames!=source_headers: raise SystemExit('unexpected Heart trace header')
            writer=csv.DictWriter(target,fieldnames=headers,lineterminator='\n');writer.writeheader()
            count=0
            for row in reader:
                if count>=27*201 or None in row or any(value is None for value in row.values()):
                    raise SystemExit('malformed or oversized Heart trace')
                writer.writerow({k:row[k] for k in headers});count+=1
            if count!=27*201: raise SystemExit('incomplete Heart trace')
        target.flush()
        os.link(temporary,out)
    finally:
        temporary.unlink(missing_ok=True)
print(f'normalized {count} Heart records; no external solver provenance implied')
