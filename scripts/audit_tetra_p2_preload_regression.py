#!/usr/bin/env python3
"""Compare pressure-only nonlinear FSI against its prior pinned initial state and run."""
import json,sys
from pathlib import Path

def main():
    now,prior,out=map(Path,sys.argv[1:4]);a=json.loads(now.read_text());b=json.loads(prior.read_text())
    if a['topology']['mode']!='replacement-cauchy' or b['topology']['mode']!='replacement-cauchy' or len(a['steps'])!=10 or len(b['steps'])!=10:raise ValueError('wrong fixture')
    initial=('vertices','velocity','pressure','momentum_residual_n','circuit_pressure_pa','circuit_volumes_m3','initial_solid_displacement_m')
    final=('fluid_velocity_m_s','fluid_pressure_pa','solid_displacement_m','solid_velocity_m_s','circuit_volumes_m3','circuit_pressures_pa')
    checks={f'initial_{k}':a['initial'][k]==b['initial'][k] for k in initial};checks.update({f'final_{k}':a['final'][k]==b['final'][k] for k in final})
    checks['no_added_traction']=not a['port_traction_offsets']['active'] and a['initial']['traction_offsets_pa'] is None
    checks['step_records_excluding_energy']=all(all(k in x and x[k]==v for k,v in y.items() if k!='energy_balance_residual_j') for x,y in zip(a['steps'],b['steps']))
    checks['energy_residual_roundoff']=max(abs(x['energy_balance_residual_j']-y['energy_balance_residual_j']) for x,y in zip(a['steps'],b['steps']))<1e-18
    result={'checks_passed':all(checks.values()),'checks':checks,'scope':'same synthetic pressure-only nonlinear FSI startup'}
    if not result['checks_passed']:raise ValueError(str(result))
    with out.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
