#!/usr/bin/env python3
"""Compare HEART single-cell trajectories to the pinned upstream CEPS test trace."""
import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

REFERENCE_SHA = 'fa51582c9e574d0dc097d9aec1adddd85a0c57c821849011056ff1b5832ecee3'


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('reference','trajectory','binary','output'):
        p.add_argument(name,type=Path)
    args=p.parse_args()
    if args.output.exists(): raise ValueError('output already exists')
    if sha(args.reference)!=REFERENCE_SHA: raise ValueError('upstream reference SHA-256 mismatch')
    with args.reference.open() as f: source=[line.split() for line in f]
    with args.trajectory.open(newline='') as f:
        reader=csv.DictReader(f)
        if reader.fieldnames != ['time_ms','coarse_voltage_mv','fine_voltage_mv','ceps_rounded_voltage_mv']: raise ValueError('invalid trajectory header')
        heart=list(reader)
    if len(source)!=50000 or len(heart)!=50000: raise ValueError('unexpected sample count')
    accum={name:{span:{'err_sq':0.,'model_sq':0.,'max_absolute_error_mv':0.,'max_at_ms':0.} for span in ('first_100ms','full_500ms')} for name in ('coarse','fine','ceps_rounded')}
    for i,(reference,row) in enumerate(zip(source,heart),start=1):
        if len(reference)!=2: raise ValueError('invalid upstream row')
        t,ref=map(float,reference)
        actual_time=float(row['time_ms'])
        if not math.isfinite(ref) or abs(t-i*.01)>1e-8 or abs(actual_time-t)>1e-8: raise ValueError('invalid time or reference value')
        for name in ('coarse','fine','ceps_rounded'):
            model=float(row[f'{name}_voltage_mv'])
            if not math.isfinite(model): raise ValueError('invalid model value')
            for span in (('first_100ms','full_500ms') if i<=10000 else ('full_500ms',)):
                item=accum[name][span]; error=model-ref
                item['err_sq']+=error*error;item['model_sq']+=model*model
                if abs(error)>item['max_absolute_error_mv']:
                    item['max_absolute_error_mv']=abs(error);item['max_at_ms']=t
    passed=True
    for name in accum:
        for span in accum[name]:
            item=accum[name][span]
            item['relative_l2']=math.sqrt(item.pop('err_sq')/item.pop('model_sq'))
        accum[name]['first_100ms']['threshold']=.01
        accum[name]['first_100ms']['passed']=accum[name]['first_100ms']['relative_l2']<.01
        if name != 'ceps_rounded': passed=passed and accum[name]['first_100ms']['passed']
    out={'status':'passed' if passed else 'acceptance_failed','scope':'isolated ventricular cell; upstream reference trace with differing rounded rates, not an executed CEPS tissue or clinical validation','reference_sha256':REFERENCE_SHA,'trajectory_sha256':sha(args.trajectory),'binary_sha256':sha(args.binary),'samples':50000,'time_step_ms':{'coarse':.001,'fine':.0005,'ceps_rounded':.0005},'stimulus':{'start_ms':10,'end_ms':11,'amplitude_uA_mm2':.5},'rounded_variant_threshold_note':'post-hoc control; not part of the prespecified pass criterion','metrics':accum}
    args.output.write_text(json.dumps(out,indent=2)+'\n')
    if not passed: raise SystemExit('declared first-100ms comparison criterion failed')

if __name__=='__main__': main()
