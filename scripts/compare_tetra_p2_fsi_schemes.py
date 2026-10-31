#!/usr/bin/env python3
"""Compare independently audited midpoint and backward-Euler refinements."""
import json
import sys
from pathlib import Path


def main():
    midpoint = json.loads(Path(sys.argv[1]).read_text())
    backward = json.loads(Path(sys.argv[2]).read_text())
    assert midpoint['time_scheme']=='midpoint' and backward['time_scheme']=='backward-euler'
    assert midpoint['status']=='passed' and backward['status']=='passed'
    a,b = midpoint['cases'],backward['cases']
    assert [(x['steps'],x['dt_s']) for x in a]==[(x['steps'],x['dt_s']) for x in b]
    mismatch_ratios = [x['absolute_temporal_work_mismatch_j']/y['absolute_temporal_work_mismatch_j'] for x,y in zip(a,b)]
    fields = ('solid_displacement_m','fluid_velocity_m_s','fluid_pressure_pa')
    finest_difference_ratios = {field:midpoint['successive_max_differences'][field][-1]/backward['successive_max_differences'][field][-1] for field in fields}
    checks = {
        'matched_time_grids':True,
        'both_independent_audits_passed':True,
        'midpoint_interface_work_improved':all(x<1e-4 for x in mismatch_ratios),
        'midpoint_fluid_refinement_differences_smaller':finest_difference_ratios['fluid_velocity_m_s']<1. and finest_difference_ratios['fluid_pressure_pa']<1.,
    }
    result = {'schema':'tetra-p2-fsi-scheme-comparison-v1','status':'passed' if all(checks.values()) else 'failed',
              'checks':checks,'temporal_work_mismatch_ratios':mismatch_ratios,
              'finest_successive_difference_ratios':finest_difference_ratios,
              'limitations':'One synthetic Stokes pressure-ramp fixture; successive differences are not exact errors and results do not prove general superiority or clinical validity.'}
    with Path(sys.argv[3]).open('x') as stream:
        json.dump(result,stream,indent=2,allow_nan=False)
        stream.write('\n')
    print(json.dumps(result),flush=True)
    return 0 if all(checks.values()) else 1


if __name__=='__main__':
    raise SystemExit(main())
