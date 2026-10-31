#!/usr/bin/env python3
"""Check the trace audit rejects controlled corruption of a completed fixture."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

source,mesh,obs=map(Path,sys.argv[1:])
audit=Path(__file__).with_name('audit_br77_slab_traces.py')
def check(path,success):
    p=subprocess.run([sys.executable,str(audit),str(path),str(mesh),str(obs)],capture_output=True,text=True)
    if (p.returncode==0)!=success: raise SystemExit(f'unexpected audit result: {p.stdout} {p.stderr}')

def mutate_csv(path,column,value):
    with path.open(newline='') as f:
        reader=csv.DictReader(f);fields=reader.fieldnames;rows=list(reader)
    rows[0][column]=value
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');writer.writeheader();writer.writerows(rows)

check(source,True)
with tempfile.TemporaryDirectory(prefix='heart-br77-trace-audit-') as temp:
    root=Path(temp)
    for case in ('source','activation','voltage','status'):
        dest=root/case;shutil.copytree(source,dest)
        if case=='source':mutate_csv(dest/'stimulus.csv','source_ua_mm2','0.42')
        if case=='activation':mutate_csv(dest/'activation.csv','activation_s','0.019')
        if case=='voltage':mutate_csv(dest/'trace.csv','voltage_mv','nan')
        if case=='status':
            path=dest/'run.json';value=json.loads(path.read_text());value['status']='incomplete';path.write_text(json.dumps(value))
        check(dest,False)
print('baseline accepted; changed source, activation, nonfinite voltage and incomplete status rejected')
