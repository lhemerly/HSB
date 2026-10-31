#!/usr/bin/env python3
"""Controlled self-comparison and mismatch guards; no external solver claim."""
import csv
import json
from pathlib import Path
import subprocess
import sys
import tempfile

run=Path(sys.argv[1]); comparator=Path(__file__).with_name('compare_br77_slab_traces.py')
headers=['probe_id','x_m','y_m','z_m','time_ms','voltage_mv']
with (run/'trace.csv').open(newline='') as f:
    rows=[{k:row[k] for k in headers} for row in csv.DictReader(f)]

def compare(path,success):
    p=subprocess.run([sys.executable,str(comparator),str(run),str(path)],capture_output=True,text=True)
    if (p.returncode==0)!=success: raise SystemExit(f'unexpected comparator result: {p.stdout} {p.stderr}')
    return json.loads(p.stdout) if success else None

def write(path,data):
    with path.open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=headers,lineterminator='\n')
        w.writeheader();w.writerows(data)

with tempfile.TemporaryDirectory(prefix='heart-br77-compare-') as temp:
    root=Path(temp); baseline=root/'self.csv';write(baseline,rows)
    result=compare(baseline,True)
    if result['max_abs_voltage_difference_mv']!=0 or result['rms_voltage_difference_mv']!=0 or result['external_solver_provenance_verified'] is not False:
        raise SystemExit('unexpected self-comparison')
    altered=[dict(r) for r in rows];altered[100]['voltage_mv']=str(float(altered[100]['voltage_mv'])+2.)
    path=root/'offset.csv';write(path,altered)
    result=compare(path,True)
    if abs(result['max_abs_voltage_difference_mv']-2.)>1e-12 or result['physical_setup_verified'] is not False:
        raise SystemExit('unexpected numeric difference')
    for name,change in [('coordinate',lambda a:a[0].__setitem__('x_m','0.1')),
                        ('time',lambda a:a[0].__setitem__('time_ms','0.05')),
                        ('nonfinite',lambda a:a[0].__setitem__('voltage_mv','nan')),
                        ('order',lambda a:a.__setitem__(slice(0,2),[a[1],a[0]])),
                        ('duplicate',lambda a:a.__setitem__(100,dict(a[99]))),
                        ('missing',lambda a:a.pop())]:
        altered=[dict(r) for r in rows];change(altered)
        path=root/(name+'.csv');write(path,altered);compare(path,False)
print('self and offset numeric checks passed; coordinate, time, nonfinite, order, duplicate and missing-row mutations rejected')
