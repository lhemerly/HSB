#!/usr/bin/env python3
"""Independently check linear-reference qualification and production comparisons."""
import hashlib
import json
import math
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv)!=5:raise SystemExit('usage: audit_objective_continuum_reference.py TRACE_JSON REFERENCE_JSON HARMONIC_JSON OUTPUT_JSON')
    trace_raw=Path(sys.argv[1]).read_bytes();ref_raw=Path(sys.argv[2]).read_bytes();d=json.loads(trace_raw);r=json.loads(ref_raw);harmonic=json.loads(Path(sys.argv[3]).read_bytes())
    assert r['schema'] in ('objective-network-linear-continuum-reference-v1','objective-network-nonlinear-continuum-reference-v1')
    is_nonlinear = r['schema'] == 'objective-network-nonlinear-continuum-reference-v1'
    assert ('forcing_amplitude_pa' in harmonic['parameters']) == is_nonlinear
    assert hashlib.sha256(trace_raw).hexdigest()==r['source_sha256'] and r['production_cells']==d['vessel']['cells']
    assert r['status']=='qualified' and all(r['checks'].values()) and harmonic['status']=='passed' and all(harmonic['checks'].values())
    for key in ('reference_area_m2','stiffness_pa','density_kg_m3','viscosity_pa_s','length_m','resistance_pa_s_m3','reference_pressure_pa'):
        assert math.isclose(harmonic['parameters'][key],d['vessel'][key],rel_tol=1e-14,abs_tol=0.)
    assert harmonic['parameters']['period_s']==d['period_s']
    finest=r['half_step']; runs=r['runs']; assert [x['cells'] for x in runs]==[128,256,512,1024,2048] and finest['cells']==2048 and finest['substep_divisor']==2
    assert max(x['mass_error_m3'] for x in [*runs,finest])<1e-20 and max(x['equilibrium_max_derivative'] for x in [*runs,finest])<1e-12
    scales=r['field_scales'];v=d['vessel'];rows=d['observations'];n=v['cells'];assert n%8==0 and len(rows)==d['steps']; group=n//8
    p=np.asarray([[v['reference_pressure_pa']+v['stiffness_pa']*(math.sqrt(a/v['reference_area_m2'])-1.) for a,_ in row['vessel_cells']] for row in rows]).reshape(len(rows),8,group).mean(axis=2)
    q=np.asarray([[q for _,q in row['vessel_cells']] for row in rows]).reshape(len(rows),8,group).mean(axis=2)
    actual={'p':p,'q':q,'volume':np.asarray([row['compartment_volumes_m3'] for row in rows]),'compartment_pressure':np.asarray([row['compartment_pressures_pa'] for row in rows])}
    for key in scales:
        scale=scales[key];assert scale>0 and math.isfinite(scale)
        reference=np.asarray(finest[key]);actual_error=float(np.max(np.abs(actual[key]-reference)))
        recorded=r['production_comparison'][key]
        assert abs(actual_error-recorded['maximum_absolute_difference'])<=max(scale*1e-12,1e-30)
        assert abs(actual_error/scale-recorded['difference_over_finest_scale'])<1e-12
        spatial=float(np.max(np.abs(np.asarray(runs[-2][key])-np.asarray(runs[-1][key]))))/scale
        temporal=float(np.max(np.abs(np.asarray(runs[-1][key])-reference)))/scale
        assert spatial<=.005 and temporal<=.001
        assert abs(spatial-r['spatial_comparisons'][-1]['fields'][key]['difference_over_finest_scale'])<1e-12
        assert abs(temporal-r['temporal_comparison'][key]['difference_over_finest_scale'])<1e-12
    out={'trace_sha256':hashlib.sha256(trace_raw).hexdigest(),'reference_sha256':hashlib.sha256(ref_raw).hexdigest(),
         'harmonic_sha256':hashlib.sha256(Path(sys.argv[3]).read_bytes()).hexdigest(),'production_cells':n,
         'production_comparison':r['production_comparison'],'reference_checks':r['checks'],
         'scope':'Comparison arithmetic and reference qualification checks; linearized model, not nonlinear continuum or clinical validation.'}
    Path(sys.argv[4]).write_text(json.dumps(out,indent=2,sort_keys=True)+'\n');print('objective continuum reference comparison audit passed')


if __name__=='__main__':main()
