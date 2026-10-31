#!/usr/bin/env python3
"""Compare fixture vessel-grid results with their own qualified references."""
import hashlib
import json
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)<6 or (len(sys.argv)-2)%2:raise SystemExit('usage: audit_objective_vessel_refinement.py OUTPUT_JSON TRACE_JSON REFERENCE_JSON [TRACE_JSON REFERENCE_JSON ...]')
    pairs=[]
    for index in range(2,len(sys.argv),2):
        tp=Path(sys.argv[index]);rp=Path(sys.argv[index+1]);tb=tp.read_bytes();rb=rp.read_bytes();t=json.loads(tb);r=json.loads(rb)
        assert r['status']=='qualified' and all(r['checks'].values()) and r['source_sha256']==hashlib.sha256(tb).hexdigest() and r['production_cells']==t['vessel']['cells']
        pairs.append((tp,rp,t,r,hashlib.sha256(tb).hexdigest(),hashlib.sha256(rb).hexdigest()))
    assert all(x[2]['steps']==pairs[0][2]['steps'] and x[2]['period_s']==pairs[0][2]['period_s'] for x in pairs)
    assert all(a[2]['vessel']['cells']<b[2]['vessel']['cells'] for a,b in zip(pairs,pairs[1:]))
    base=np.asarray([[z for key in ('source_start_m3_s','source_end_m3_s') for z in row[key]] for row in pairs[0][2]['observations']]);scale=float(np.max(np.abs(base)));report=[]
    for tp,rp,t,r,th,rh in pairs:
        source=np.asarray([[z for key in ('source_start_m3_s','source_end_m3_s') for z in row[key]] for row in t['observations']]);diff=float(np.max(np.abs(source-base)))
        report.append({'cells':t['vessel']['cells'],'trace':tp.name,'trace_sha256':th,'reference':rp.name,'reference_sha256':rh,
                       'pressure_error_over_reference_peak':r['production_comparison']['p']['difference_over_finest_scale'],
                       'flow_error_over_reference_peak':r['production_comparison']['q']['difference_over_finest_scale'],
                       'maximum_source_difference_m3_s':diff,'source_difference_over_baseline_peak':diff/scale if scale else None,
                       'maximum_pressure_strain':r['maximum_observed_pressure_strain'],'maximum_mach':r['maximum_observed_mach']})
    out={'cases':report,'pressure_error_decreases':all(a['pressure_error_over_reference_peak']>b['pressure_error_over_reference_peak'] for a,b in zip(report,report[1:])),
         'flow_error_decreases':all(a['flow_error_over_reference_peak']>b['flow_error_over_reference_peak'] for a,b in zip(report,report[1:])),
         'scope':'Each coupled run is compared with its own source-driven linear continuum reference, projected to eight common spatial regions. The sources may differ. No nonlinear or clinical accuracy claim.'}
    Path(sys.argv[1]).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print('objective vessel refinement comparison completed')


if __name__=='__main__':main()
