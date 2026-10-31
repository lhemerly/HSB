#!/usr/bin/env python3
"""Exercise time-refinement acceptance and rejection on controlled corruptions."""
import csv
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

coarse,fine,mesh,observation=map(Path,sys.argv[1:])
here=Path(__file__).parent
def audit(path):
    return subprocess.run([sys.executable,str(here/'audit_br77_time_refinement.py'),
                           str(coarse),str(path),str(mesh),str(observation)],capture_output=True,text=True)

baseline=audit(fine)
if baseline.returncode or json.loads(baseline.stdout)['status']!='passed':
    raise SystemExit(f'baseline rejected: {baseline.stdout} {baseline.stderr}')
with tempfile.TemporaryDirectory(prefix='heart-br77-time-guards-') as tmp:
    root=Path(tmp)
    voltage=root/'voltage';shutil.copytree(fine,voltage)
    path=voltage/'trace.csv'
    with path.open(newline='') as f:
        reader=csv.DictReader(f);fields=reader.fieldnames;rows=list(reader)
    rows[-1]['voltage_mv']=str(float(rows[-1]['voltage_mv'])+2.)
    with path.open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=fields,lineterminator='\n');writer.writeheader();writer.writerows(rows)
    result=audit(voltage)
    if result.returncode==0 or json.loads(result.stdout)['gates']['max_sampled_voltage_difference_mv_le_0_5']:
        raise SystemExit('voltage threshold violation accepted')
    invalid=root/'invalid';shutil.copytree(fine,invalid)
    manifest=invalid/'run.json';data=json.loads(manifest.read_text());data['time_factor']=1;manifest.write_text(json.dumps(data))
    if audit(invalid).returncode==0: raise SystemExit('inconsistent time factor accepted')
    malformed=root/'malformed';shutil.copytree(fine,malformed)
    (malformed/'trace.csv').write_text('invalid\n')
    output=root/'normalized.csv'
    normalizer=here/'normalize_br77_heart_trace.py'
    result=subprocess.run([sys.executable,str(normalizer),str(malformed),str(output)],capture_output=True,text=True)
    if result.returncode==0 or output.exists(): raise SystemExit('partial output from malformed input')
    output.write_text('do not overwrite')
    result=subprocess.run([sys.executable,str(normalizer),str(fine),str(output)],capture_output=True,text=True)
    if result.returncode==0 or output.read_text()!='do not overwrite': raise SystemExit('existing output overwritten')
print('baseline passed; voltage threshold and inconsistent factor rejected; normalizer preserves output on failure')
