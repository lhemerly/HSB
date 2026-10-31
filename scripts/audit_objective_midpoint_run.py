#!/usr/bin/env python3
"""Audit midpoint circulation run accounting against raw component states."""
import hashlib
import json
import subprocess
import sys
import tempfile
from pathlib import Path
from audit_tetra_fsi_checkpoint import fluid, circulation


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: audit_objective_midpoint_run.py FIXTURE_DIR OUTPUT_JSON')
    root = Path(sys.argv[1])
    raw = (root / 'trace.json').read_bytes()
    trace = json.loads(raw)
    with tempfile.TemporaryDirectory() as directory:
        output = Path(directory) / 'components.json'
        subprocess.run([sys.executable, str(Path(__file__).with_name('audit_objective_circulation.py')),
                        str(root), str(output)], check=True, capture_output=True, text=True)
        components = json.loads(output.read_text())
    assert components['trace_sha256'] == hashlib.sha256(raw).hexdigest()
    direct = trace['direct_steps']
    resumed = trace['resumed_steps']
    assert len(direct) == len(resumed) == len(components['states']) == 2
    assert direct == resumed
    per = trace['per_probe_work']
    max_probe = trace['max_probe_work']
    initial_fluid = fluid((root / 'fluid0-layout.bin').read_bytes(), (root / 'fluid0-state.bin').read_bytes())[1]
    circuit_layout = (root / 'circuit-layout.bin').read_bytes()
    initial_circuit = circulation(circuit_layout, (root / 'circuit0-state.bin').read_bytes())[1]
    for step, name, component in zip(direct, ('first', 'next'), components['states']):
        row = trace[name]
        assert step['time_s'] == component['time_s']
        assert step['port_pressures_pa'] == row['pressure_pa']
        assert step['port_relative_volumes_m3'] == row['port_volume_m3']
        assert step['port_source_start_m3_s'] == row['source_start_m3_s']
        assert step['port_source_end_m3_s'] == row['source_end_m3_s']
        for field in ('fsi_evaluations', 'network_evaluations', 'network_steps', 'network_attempts'):
            assert step[field] == row[field]
        assert abs(step['total_volume_change_m3'] - component['total_change_m3']) < 1e-18
        independent_cumulative = ((component['circuit_volume_m3'] - initial_circuit)
                                  + (component['fluid_volume_m3'] - initial_fluid))
        assert abs(step['cumulative_volume_change_m3'] - independent_cumulative) < 1e-18
        assert abs(step['cumulative_volume_change_m3']) <= trace['cumulative_volume_limit']
    for field in ('fsi_evaluations', 'network_evaluations', 'network_steps', 'network_attempts'):
        assert trace['direct_usage'][field] == sum(step[field] for step in direct)
    assert trace['resumed_usage'] == trace['direct_usage']
    assert trace['direct_mortar']['admitted_work'] == per * trace['direct_usage']['fsi_evaluations']
    assert trace['resumed_mortar']['admitted_work'] == trace['direct_mortar']['admitted_work']
    assert trace['direct_mortar']['retry_reserved_work'] == 0
    assert trace['resumed_mortar']['retry_reserved_work'] == max_probe
    assert trace['retry_usage']['fsi_evaluations'] * per == max_probe
    assert trace['resumed_mortar']['maximum_work'] == trace['max_total_mortar_work']
    assert trace['resumed_mortar']['admitted_work'] + max_probe <= trace['max_total_mortar_work']
    report = {'trace_sha256': components['trace_sha256'], 'component_sha256': components['component_sha256'],
              'steps': len(direct), 'fsi_evaluations': trace['direct_usage']['fsi_evaluations'],
              'admitted_mortar_work': trace['direct_mortar']['admitted_work'],
              'retry_reserved_mortar_work': trace['resumed_mortar']['retry_reserved_work'],
              'cumulative_volume_changes_m3': [step['cumulative_volume_change_m3'] for step in direct],
              'scope': 'Two-step midpoint run ledger and split retry, independently checked against component, port flux and volume reconstruction. Physical endpoint equality is checked by the Rust test. No checkpoint, convergence, anatomical or clinical validation.'}
    Path(sys.argv[2]).write_text(json.dumps(report, indent=2, sort_keys=True) + '\n')
    print('independent midpoint run audit passed')


if __name__ == '__main__':
    main()
