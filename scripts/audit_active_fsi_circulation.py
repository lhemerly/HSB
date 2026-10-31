#!/usr/bin/env python3
"""Independently check recorded pressure and volume arithmetic for the fixture."""
import hashlib
import json
import math
import sys
from pathlib import Path


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: audit_active_fsi_circulation.py TRACE_JSON REPORT_JSON')
    raw = Path(sys.argv[1]).read_bytes(); data = json.loads(raw)
    assert data['schema'] == 'heart-active-fsi-solid-v1' and len(data['states']) == 3
    c = data['circulation']; rows = c['observations']; assert len(rows) == 2
    dt = data['dt_s']; assert dt == 0.0001 and c['activation_effect_m'] > 1e-15
    old_circuit = c['initial_circuit_volume_m3']; old_fluid = c['initial_fluid_volume_m3']
    output = []
    for row in rows:
        assert all(math.isfinite(row[k]) for k in ('fluid_volume_m3','circuit_volume_m3',
                   'circuit_source_residual_m3','total_volume_change_m3','maximum_pressure_residual_pa'))
        volumes=row['compartment_volumes_m3']; pressures=row['compartment_pressures_pa']
        ports=row['port_pressures_pa']; exchange=row['port_relative_volumes_m3']
        start=row['source_start_m3_s']; end=row['source_end_m3_s']
        assert all(len(a)==2 and all(math.isfinite(x) for x in a) for a in (volumes,pressures,ports,exchange,start,end))
        reference = [(volumes[0]-100e-6)*133.322387415/(2e-6),
                     (volumes[1]-200e-6)*133.322387415/(4e-6)]
        pressure_law_error=max(abs(a-b) for a,b in zip(reference,pressures))
        pressure_residual=max(abs(a-b) for a,b in zip(ports,pressures))
        source_error=max(abs(0.5*dt*(a+b)-v) for a,b,v in zip(start,end,exchange))
        circuit_change=row['circuit_volume_m3']-old_circuit
        fluid_change=row['fluid_volume_m3']-old_fluid
        source_residual=circuit_change-sum(exchange)
        total_change=circuit_change+fluid_change
        assert pressure_law_error<1e-8 and pressure_residual<=c['pressure_tolerance_pa']
        assert abs(pressure_residual-row['maximum_pressure_residual_pa'])<1e-12
        assert source_error<1e-20 and abs(source_residual-row['circuit_source_residual_m3'])<1e-20
        assert abs(total_change-row['total_volume_change_m3'])<1e-20
        assert abs(source_residual)<=c['volume_tolerance_m3'] and abs(total_change)<=c['volume_tolerance_m3']
        output.append({'pressure_law_error_pa':pressure_law_error,'pressure_residual_pa':pressure_residual,
                       'source_quadrature_error_m3':source_error,'source_residual_m3':source_residual,
                       'total_volume_change_m3':total_change})
        old_circuit=row['circuit_volume_m3'];old_fluid=row['fluid_volume_m3']
    report={'trace_sha256':hashlib.sha256(raw).hexdigest(),'checks_passed':True,'states':output,
            'scope':'Independent pressure-law and recorded port/source/volume arithmetic for two synthetic steps; not a fluid/interface reassembly or independent 0D/1D trajectory, spatial refinement or clinical validation.'}
    with Path(sys.argv[2]).open('x') as out:
        json.dump(report,out,indent=2,sort_keys=True,allow_nan=False);out.write('\n')
    print('active FSI/circulation pressure and volume audit passed')


if __name__ == '__main__': main()
