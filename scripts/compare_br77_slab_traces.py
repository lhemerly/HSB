#!/usr/bin/env python3
"""Compare normalized slab voltage traces without asserting physical equivalence.

Usage: compare_br77_slab_traces.py HEART_RUN_DIR NORMALIZED_OTHER.csv
The other file has exact ordered headers probe_id,x_m,y_m,z_m,time_ms,voltage_mv,
with 201 sample-major rows per 27 points. No interpolation or time alignment is
performed. Units and physical/source provenance require independent validation.
"""
import csv
import json
import math
from pathlib import Path
import sys

heart=Path(sys.argv[1])
other=Path(sys.argv[2])
if (heart/'run.json').stat().st_size > 65_536: raise SystemExit('manifest size limit')
manifest=json.loads((heart/'run.json').read_text())
csv.field_size_limit(4096)
if (manifest.get('schema')!='heart-br77-slab-traces-v1' or manifest.get('status')!='completed'
        or manifest.get('probes')!=27 or manifest.get('samples_per_probe')!=201
        or manifest.get('sample_period_ms')!=.1 or manifest.get('end_time_ms')!=20.
        or manifest.get('equation_variant') not in (None, 'cellml', 'ceps-rounded')):
    raise SystemExit('invalid Heart run manifest')

def rows(path,header):
    if path.stat().st_size > 32*1024*1024: raise SystemExit(f'{path.name}: file size limit')
    result=[]
    with path.open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames != header: raise SystemExit(f'{path.name}: header mismatch')
        for row in reader:
            if len(result) >= 27*201: raise SystemExit(f'{path.name}: row limit')
            if None in row or any(value is None for value in row.values()):
                raise SystemExit(f'{path.name}: malformed CSV row')
            result.append(row)
    return result

point=['probe_id','x_m','y_m','z_m','time_ms','voltage_mv']
heart_header=['probe_id','node_id','x_m','y_m','z_m','time_ms','voltage_mv','m','h','j','calcium','d','f','x1']
a=rows(heart/'trace.csv',heart_header)
b=rows(other,point)
if len(a)!=27*201 or len(b)!=len(a): raise SystemExit('trace row count mismatch')
series_a=[[] for _ in range(27)]
series_b=[[] for _ in range(27)]
errors=[]
per_probe=[0.]*27
for i,(left,right) in enumerate(zip(a,b,strict=True)):
    sample,probe=divmod(i,27)
    try:
        if int(left['probe_id'])!=probe or int(right['probe_id'])!=probe:
            raise SystemExit('probe identity or ordering mismatch')
        coords_a=[float(left[k]) for k in ('x_m','y_m','z_m')]
        coords_b=[float(right[k]) for k in ('x_m','y_m','z_m')]
        time_a,time_b=float(left['time_ms']),float(right['time_ms'])
        voltage_a,voltage_b=float(left['voltage_mv']),float(right['voltage_mv'])
    except (ValueError,TypeError,KeyError) as e:
        raise SystemExit(f'invalid sample: {e}') from e
    if not all(math.isfinite(x) for x in coords_a+coords_b+[time_a,time_b,voltage_a,voltage_b]):
        raise SystemExit('nonfinite sample')
    expected_point=([0.,.003,.006][probe//9], [0.,.0005,.001][(probe//3)%3], [0.,.0005,.001][probe%3])
    if (any(abs(x-y)>1e-16 for x,y in zip(coords_a,coords_b,strict=True))
            or any(abs(x-y)>1e-16 for x,y in zip(coords_a,expected_point,strict=True))):
        raise SystemExit('probe coordinates mismatch')
    if abs(voltage_a)>1e6 or abs(voltage_b)>1e6:
        raise SystemExit('voltage outside numerical bounds')
    if abs(time_a-sample*.1)>1e-8 or abs(time_b-time_a)>1e-8:
        raise SystemExit('sample time mismatch')
    diff=voltage_b-voltage_a
    errors.append(diff)
    per_probe[probe]=max(per_probe[probe],abs(diff))
    series_a[probe].append((time_a,voltage_a))
    series_b[probe].append((time_b,voltage_b))

def crossing(series):
    for (t0,v0),(t1,v1) in zip(series,series[1:]):
        if v0 < -40. <= v1:
            return t0+(t1-t0)*(-40.-v0)/(v1-v0)
    return None

activation=[]
for probe in range(27):
    left,right=crossing(series_a[probe]),crossing(series_b[probe])
    activation.append({'probe_id':probe,'heart_sampled_activation_ms':left,
                       'other_sampled_activation_ms':right,
                       'other_minus_heart_ms':None if left is None or right is None else right-left})
print(json.dumps({'scope':'numeric comparison of supplied aligned samples only',
                  'heart_equation_variant':manifest.get('equation_variant', 'legacy-unrecorded'),
                  'physical_setup_verified':False,'external_solver_provenance_verified':False,
                  'clinical_validation':False,'samples':len(errors),'probes':27,
                  'max_abs_voltage_difference_mv':max(abs(x) for x in errors),
                  'rms_voltage_difference_mv':math.sqrt(math.fsum(x*x for x in errors)/len(errors)),
                  'mean_signed_other_minus_heart_mv':math.fsum(errors)/len(errors),
                  'max_abs_voltage_difference_by_probe_mv':per_probe,
                  'sampled_activation_times':activation},sort_keys=True,allow_nan=False))
