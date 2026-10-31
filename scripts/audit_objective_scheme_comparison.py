#!/usr/bin/env python3
"""Compare recorded vessel schemes against their own qualified references."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)<8 or (len(sys.argv)-2)%2:raise SystemExit('usage: audit_objective_scheme_comparison.py OUTPUT TRACE REFERENCE [TRACE REFERENCE ...]')
    entries={}
    for i in range(2,len(sys.argv),2):
        tp=Path(sys.argv[i]);rp=Path(sys.argv[i+1]);tb=tp.read_bytes();rb=rp.read_bytes();t=json.loads(tb);r=json.loads(rb)
        scheme=t['vessel'].get('spatial_scheme','maccormack');n=t['vessel']['cells'];key=(n,scheme)
        assert key not in entries and scheme in ('maccormack','minmod','mc') and r['status']=='qualified'
        assert r['schema']=='objective-network-nonlinear-continuum-reference-v1' and all(r['checks'].values())
        assert r['source_sha256']==hashlib.sha256(tb).hexdigest() and r['production_cells']==n and t['steps']==256 and t['period_s']==.008
        sources=np.asarray([[z for k in ('source_start_m3_s','source_end_m3_s') for z in row[k]] for row in t['observations']])
        entries[key]={'trace':tp.name,'trace_sha256':hashlib.sha256(tb).hexdigest(),'reference':rp.name,'reference_sha256':hashlib.sha256(rb).hexdigest(),
          'pressure_error_over_reference_peak':r['production_comparison']['p']['difference_over_finest_scale'],
          'flow_error_over_reference_peak':r['production_comparison']['q']['difference_over_finest_scale'],'sources':sources}
    cells=sorted({n for n,_ in entries});assert all((n,s) in entries for n in cells for s in ('maccormack','minmod','mc'))
    table=[]
    for n in cells:
        base=entries[(n,'maccormack')]['sources'];scale=float(np.max(np.abs(base)))
        for scheme in ('maccormack','minmod','mc'):
            entry=entries[(n,scheme)];difference=float(np.max(np.abs(entry['sources']-base)))
            table.append({'cells':n,'scheme':scheme,**{k:v for k,v in entry.items() if k!='sources'},
              'maximum_source_difference_m3_s':difference,'source_difference_over_baseline_peak':difference/scale if scale else None})
    out={'cases':table,'scope':'Synthetic coupled case: each scheme uses its own recorded 3D source and qualified nonlinear reference, projected to eight common regions. No universal ranking or clinical validation.'}
    Path(sys.argv[1]).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print('objective vessel scheme comparison completed')


if __name__=='__main__':main()
