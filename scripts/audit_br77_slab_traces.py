#!/usr/bin/env python3
"""Audit Heart BR77 slab traces against geometry and archived observations.

This reassembles the nodal source from tetrahedra and checks sampled voltage
brackets. It does not validate a physical model or an external simulator.
Usage: audit_br77_slab_traces.py RUN_DIR MESH_EXPORT_DIR OBSERVATION_LOG
"""
import ast
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import xml.etree.ElementTree as ET

run, mesh_dir, observation = map(Path,sys.argv[1:])
if any(p.stat().st_size>65_536 for p in (run/'run.json',mesh_dir/'manifest.json')):
    raise SystemExit('manifest size limit')
if (mesh_dir/'slab.vtu').stat().st_size>64*1024*1024 or observation.stat().st_size>8*1024*1024:
    raise SystemExit('audit input size limit')
csv.field_size_limit(4096)
manifest=json.loads((run/'run.json').read_text())
mesh_manifest=json.loads((mesh_dir/'manifest.json').read_text())
r=manifest['refinement']
if (manifest['schema']!='heart-br77-slab-traces-v1' or manifest['status']!='completed'
        or manifest['mesh_fixture']!='br77-slab-v1' or r not in (1,2,4)
        or mesh_manifest['refinement']!=r or manifest['external_solver_run'] is not False):
    raise SystemExit('manifest mismatch')
time_factor=manifest.get('time_factor',1)
if type(time_factor) is not int or time_factor not in (1,2): raise SystemExit('invalid time factor')
steps=40000*time_factor
if manifest.get('steps',steps)!=steps or manifest.get('time_step_ms')!=.0005/time_factor:
    raise SystemExit('time step or count mismatch')
for key,value in [('sample_period_ms',.1),('end_time_ms',20.),
                  ('pulse_duration_ms',1.),('pulse_ua_mm2',.5),('threshold_mv',-40.),
                  ('longitudinal_diffusion_m2_s',.000115),('transverse_diffusion_m2_s',.000015)]:
    if manifest[key]!=value: raise SystemExit(f'wrong {key}')
if manifest['stimulus_projection']!='cellwise_constant_lumped_volume':
    raise SystemExit('wrong stimulus projection')
piece=ET.parse(mesh_dir/'slab.vtu').find('./UnstructuredGrid/Piece')
coord=[float(v) for v in piece.find('./Points/DataArray').text.split()]
points=list(zip(coord[::3],coord[1::3],coord[2::3],strict=True))
raw=[int(v) for v in piece.find('./Cells/DataArray[@Name="connectivity"]').text.split()]
cells=list(zip(raw[::4],raw[1::4],raw[2::4],raw[3::4],strict=True))
labels=[int(v) for v in piece.find('./CellData/DataArray[@Name="stim_region"]').text.split()]
expected_nodes=(12*r+1)*(2*r+1)**2
if len(points)!=expected_nodes or len(cells)!=288*r**3 or len(labels)!=len(cells):
    raise SystemExit('mesh counts')
if manifest['nodes']!=len(points) or manifest['tetrahedra']!=len(cells) or manifest['probes']!=27 or manifest['samples_per_probe']!=201:
    raise SystemExit('trace manifest counts')
if manifest['node_work']!=len(points)*steps or manifest['cell_work']!=len(cells)*steps:
    raise SystemExit('work count mismatch')
vol=[0.]*len(points)
load=[0.]*len(points)
for ids,label in zip(cells,labels,strict=True):
    p=[points[i] for i in ids]
    a,b,c=[[p[i][j]-p[0][j] for j in range(3)] for i in (1,2,3)]
    det=a[0]*(b[1]*c[2]-b[2]*c[1])-a[1]*(b[0]*c[2]-b[2]*c[0])+a[2]*(b[0]*c[1]-b[1]*c[0])
    selected=all(x[0]<=.0015+1e-14 for x in p)
    if not math.isfinite(det) or det<=0 or label!=(1 if selected else 2): raise SystemExit('mesh label or orientation')
    weight=det/24
    for i in ids:
        vol[i]+=weight
        load[i]+=weight*(.5 if selected else 0.)

def read(name,header):
    path=run/name
    if path.stat().st_size>32*1024*1024: raise SystemExit(f'{name} file size limit')
    maximum=max(expected_nodes,27*201)
    result=[]
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames!=header: raise SystemExit(f'{name} header')
        for row in reader:
            if len(result)>=maximum: raise SystemExit(f'{name} row limit')
            if None in row or any(value is None for value in row.values()):
                raise SystemExit(f'{name} malformed CSV row')
            result.append(row)
    return result
def numbers(row, keys):
    out=[float(row[k]) for k in keys]
    if not all(math.isfinite(x) for x in out): raise SystemExit('nonfinite value')
    return out
xyz=['x_m','y_m','z_m']
def position(row,node):
    if int(row['node_id'])!=node or any(abs(a-b)>1e-16 for a,b in zip(numbers(row,xyz),points[node],strict=True)):
        raise SystemExit('node identity or coordinate mismatch')
source=read('stimulus.csv',['node_id',*xyz,'source_ua_mm2','lumped_volume_m3'])
if len(source)!=len(points): raise SystemExit('source count')
integral=[]
for i,row in enumerate(source):
    position(row,i)
    value,mass=numbers(row,['source_ua_mm2','lumped_volume_m3'])
    if abs(mass-vol[i])>vol[i]*1e-11 or abs(value-load[i]/vol[i])>1e-11:
        raise SystemExit('source or mass mismatch')
    integral.append(value*mass)
source_integral=math.fsum(integral)
if abs(source_integral-7.5e-10)>7.5e-22 or abs(manifest['source_integral_ua_mm2_m3']-source_integral)>7.5e-22:
    raise SystemExit('source integral gate')
activation=read('activation.csv',['node_id',*xyz,'activation_s'])
if len(activation)!=len(points): raise SystemExit('activation count')
times=[]
for i,row in enumerate(activation):
    position(row,i)
    t=float(row['activation_s']) if row['activation_s'] else None
    if t is not None and (not math.isfinite(t) or not 0<=t<=.020000000001): raise SystemExit('activation time')
    times.append(t)
if sum(t is not None for t in times)!=manifest['activated_nodes']: raise SystemExit('activated count')
n=2*r
idx=lambda i,j,k:(i*(n+1)+j)*(n+1)+k
probes=[idx(i,j,k) for i in (0,6*r,12*r) for j in (0,r,2*r) for k in (0,r,2*r)]
headers=['probe_id','node_id',*xyz,'time_ms','voltage_mv','m','h','j','calcium','d','f','x1']
trace=read('trace.csv',headers)
if len(trace)!=27*201: raise SystemExit('trace row count')
by_probe=[[] for _ in probes]
initial=[-84.624,.011,.988,.975,1e-4,.003,.994,.0001]
for row_index,row in enumerate(trace):
    sample,probe=divmod(row_index,27)
    if int(row['probe_id'])!=probe: raise SystemExit('probe ordering')
    node=probes[probe]
    position(row,node)
    values=numbers(row,['time_ms','voltage_mv','m','h','j','calcium','d','f','x1'])
    t=values[0]
    if abs(t-sample*.1)>1e-8: raise SystemExit('sample time mismatch')
    if not all(0<=values[i]<=1 for i in (2,3,4,6,7,8)) or values[5]<=0: raise SystemExit('invalid cell states')
    if sample==0 and any(abs(a-b)>1e-12 for a,b in zip(values[1:],initial,strict=True)):
        raise SystemExit('initial state mismatch')
    by_probe[probe].append((t/1000.,values[1]))
for probe,node in enumerate(probes):
    crossing=times[node]
    if crossing is None: raise SystemExit('unactivated probe')
    series=by_probe[probe]
    bracket=next(((a[0],b[0]) for a,b in zip(series,series[1:]) if a[1]<-40.<=b[1]),None)
    if bracket is None or not bracket[0]-1e-12<=crossing<=bracket[1]+1e-12:
        raise SystemExit('activation not bracketed by sampled voltage')
text=observation.read_text()
pat=rf'BR77 slab projected=true spatial refinement={r} weighted_means_s=(\[[^\n]*?\]) near_common_s=(\[[^\n]*?\]) far_common_s=(\[[^\n]*?\])'
m=re.search(pat,text)
if not m: raise SystemExit('archived spatial observation missing')
old=[ast.literal_eval(m.group(i)) for i in (2,3)]
current=[[times[probes[offset+j]] for j in range(9)] for offset in (0,18)]
max_diff=max(abs(a-b) for a_side,b_side in zip(current,old,strict=True) for a,b in zip(a_side,b_side,strict=True))
if max_diff>(2e-12 if time_factor==1 else 1e-5):
    raise SystemExit('activation differs from archived study beyond declared tolerance')
print(json.dumps({'status':'passed','refinement':r,'time_factor':time_factor,'trace_rows':len(trace),'nodes':len(points),
                  'projected_source_integral':source_integral,'max_archived_activation_difference_s':max_diff,
                  'trace_sha256':hashlib.sha256((run/'trace.csv').read_bytes()).hexdigest(),
                  'activation_sha256':hashlib.sha256((run/'activation.csv').read_bytes()).hexdigest(),
                  'stimulus_sha256':hashlib.sha256((run/'stimulus.csv').read_bytes()).hexdigest(),
                  'manifest_sha256':hashlib.sha256((run/'run.json').read_bytes()).hexdigest(),
                  'mesh_vtu_sha256':hashlib.sha256((mesh_dir/'slab.vtu').read_bytes()).hexdigest(),
                  'ceps_import_or_run_observed':False},sort_keys=True,allow_nan=False))
