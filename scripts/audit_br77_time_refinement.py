#!/usr/bin/env python3
"""Check the predeclared two-step-size Heart-only slab comparisons.

Usage: audit_br77_time_refinement.py COARSE_RUN FINE_RUN MESH_DIR OBSERVATION
This compares two Heart runs and is not an independent solver validation.
"""
import csv
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

coarse,fine,mesh,observation=map(Path,sys.argv[1:])
here=Path(__file__).parent

def run_json(script,*args):
    result=subprocess.run([sys.executable,str(here/script),*map(str,args)],capture_output=True,text=True)
    if result.returncode!=0: raise SystemExit(f'{script} failed: {result.stderr.strip()}')
    return json.loads(result.stdout)

coarse_audit=run_json('audit_br77_slab_traces.py',coarse,mesh,observation)
fine_audit=run_json('audit_br77_slab_traces.py',fine,mesh,observation)
if (coarse_audit['refinement']!=fine_audit['refinement']
        or coarse_audit['time_factor']!=1 or fine_audit['time_factor']!=2
        or coarse_audit['mesh_vtu_sha256']!=fine_audit['mesh_vtu_sha256']):
    raise SystemExit('run identities or time factors differ from plan')
source_equal=(coarse/'stimulus.csv').read_bytes()==(fine/'stimulus.csv').read_bytes()
with tempfile.TemporaryDirectory(prefix='heart-br77-time-') as temp:
    normalized=Path(temp)/'fine.csv'
    n=subprocess.run([sys.executable,str(here/'normalize_br77_heart_trace.py'),str(fine),str(normalized)],capture_output=True,text=True)
    if n.returncode: raise SystemExit(f'normalization failed: {n.stderr}')
    comparison=run_json('compare_br77_slab_traces.py',coarse,normalized)

def read_activation(run):
    with (run/'activation.csv').open(newline='') as f:
        rows=list(csv.DictReader(f))
    return [float(row['activation_s']) if row['activation_s'] else None for row in rows]

def probe_nodes(run):
    with (run/'trace.csv').open(newline='') as f:
        reader=csv.DictReader(f)
        return [int(next(reader)['node_id']) for _ in range(27)]

a=read_activation(coarse);b=read_activation(fine)
ids=probe_nodes(coarse)
if ids!=probe_nodes(fine) or len(a)!=len(b): raise SystemExit('node identity mismatch')
deltas=[]
for i in ids:
    if a[i] is None or b[i] is None: raise SystemExit('probe did not activate')
    deltas.append(abs(a[i]-b[i])*1000.)
maximum_voltage=comparison['max_abs_voltage_difference_mv']
maximum_activation=max(deltas)
gates={'identical_projected_stimulus':source_equal,
       'max_probe_activation_difference_ms_le_0_01':maximum_activation<=.01,
       'max_sampled_voltage_difference_mv_le_0_5':maximum_voltage<=.5}
if not all(math.isfinite(x) for x in [maximum_voltage,maximum_activation,comparison['rms_voltage_difference_mv']]):
    raise SystemExit('nonfinite comparison')
result={'status':'passed' if all(gates.values()) else 'failed','gates':gates,
        'refinement':coarse_audit['refinement'],'max_activation_difference_ms':maximum_activation,
        'max_sampled_voltage_difference_mv':maximum_voltage,
        'rms_sampled_voltage_difference_mv':comparison['rms_voltage_difference_mv'],
        'coarse_audit':coarse_audit,'fine_audit':fine_audit,
        'mesh_and_physical_context':'same Heart fixture; no external solver run',
        'independent_solver_validation':False,'clinical_validation':False}
print(json.dumps(result,sort_keys=True,allow_nan=False))
if not all(gates.values()): raise SystemExit(1)
