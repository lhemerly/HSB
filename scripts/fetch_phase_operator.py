#!/usr/bin/env python3
"""Acquire the fresh evaluation case without decoding its field tensors."""
import hashlib
import json
from pathlib import Path
import shutil
import time

from fetch_pulsatile_multicase import fetch

manifest_path=Path(__file__).with_name('phase-operator-assets.json')
manifest=json.loads(manifest_path.read_text())
item=next(x for x in manifest['files'] if x['split']=='evaluation')
if shutil.disk_usage('.').free<2*item['bytes']+1_000_000_000:raise RuntimeError('insufficient download/archive space')
result=fetch(item,manifest)
record={'manifest_sha256':hashlib.sha256(manifest_path.read_bytes()).hexdigest(),'asset':result,'evaluation_tensors_decoded':False}
out=Path('data/phase-operator-validation')/f'acquisition-{time.time_ns()}.json'
with out.open('x') as stream:json.dump(record,stream,indent=2);stream.write('\n')
print(json.dumps(record),flush=True)
