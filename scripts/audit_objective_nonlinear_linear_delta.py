#!/usr/bin/env python3
"""Compare qualified nonlinear and linear reference trajectories for one trace."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)!=5:raise SystemExit('usage: audit_objective_nonlinear_linear_delta.py TRACE_JSON LINEAR_JSON NONLINEAR_JSON OUTPUT_JSON')
    paths=[Path(p) for p in sys.argv[1:4]];raw=[p.read_bytes() for p in paths];trace,linear,nonlinear=[json.loads(x) for x in raw]
    source=hashlib.sha256(raw[0]).hexdigest()
    assert linear['schema']=='objective-network-linear-continuum-reference-v1' and nonlinear['schema']=='objective-network-nonlinear-continuum-reference-v1'
    assert linear['status']==nonlinear['status']=='qualified' and linear['source_sha256']==nonlinear['source_sha256']==source
    assert linear['production_cells']==nonlinear['production_cells']==trace['vessel']['cells']
    out={}
    for key in ('p','q','volume','compartment_pressure'):
        a=np.asarray(linear['half_step'][key]);b=np.asarray(nonlinear['half_step'][key]);assert a.shape==b.shape
        diff=float(np.max(np.abs(a-b)));scale=nonlinear['field_scales'][key];assert scale>0
        out[key]={'maximum_absolute_difference':diff,'difference_over_nonlinear_peak':diff/scale}
    result={'inputs':[{'filename':p.name,'sha256':hashlib.sha256(r).hexdigest()} for p,r in zip(paths,raw)],'production_cells':trace['vessel']['cells'],
            'fields':out,'scope':'Difference between two qualified staggered references at matched grid and time settings with the same recorded source; not a rigorous nonlinear error bound.'}
    Path(sys.argv[4]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print('matched nonlinear and linear reference comparison completed')


if __name__=='__main__':main()
