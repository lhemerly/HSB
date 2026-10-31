#!/usr/bin/env python3
"""Compare unchanged constant-traction solver states to a prior pinned fixture."""
import json,sys
from pathlib import Path

def main():
    current,reference,output=map(Path,sys.argv[1:4]);a=json.loads(current.read_text());b=json.loads(reference.read_text())
    if a['topology']['mode']!='replacement-balanced' or b['topology']['mode']!='replacement-balanced' or len(a['steps'])!=10 or len(b['steps'])!=10:raise ValueError('fixture mismatch')
    fields=('fluid_velocity_m_s','fluid_pressure_pa','solid_displacement_m','solid_velocity_m_s','circuit_volumes_m3','circuit_pressures_pa')
    checks={k:a['final'][k]==b['final'][k] for k in fields}
    checks['step_records_excluding_energy']=all(all(k in x and x[k]==v for k,v in y.items() if k!='energy_balance_residual_j') for x,y in zip(a['steps'],b['steps']))
    checks['energy_residual_within_roundoff']=max(abs(x['energy_balance_residual_j']-y['energy_balance_residual_j']) for x,y in zip(a['steps'],b['steps']))<1e-18
    result={'checks_passed':all(checks.values()),'checks':checks,'scope':'same 1 ms synthetic default vector-Laplacian constant-traction fixture'}
    if not result['checks_passed']:raise ValueError(str(result))
    with output.open('x') as f:json.dump(result,f,indent=2);f.write('\n')
    print(json.dumps(result))
if __name__=='__main__':main()
