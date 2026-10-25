#!/usr/bin/env python3
"""Verify a release synthetic closed cardiac 0D/1D workflow and freeze its evidence.

Build first: cargo build --release -p hemo-coupling --example closed_loop --locked
No patient data, downloads, external publication, or fitted parameters.
"""
import argparse
import datetime
import hashlib
import json
import math
from pathlib import Path
import platform
import resource
import subprocess
import time
import uuid


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, default=Path('data/coupling-validation/workflow.json'))
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = root / 'target/release/examples/closed_loop'
    sources = [root / 'Cargo.toml', root / 'Cargo.lock', root / '.github/workflows/ci.yml', Path(__file__).resolve()]
    for crate in (root / 'crates').iterdir():
        sources.append(crate / 'Cargo.toml')
        for folder in ['src', 'tests', 'examples']:
            for extension in ['*.rs', '*.wgsl']:
                sources.extend((crate / folder).rglob(extension))
    hashes = {str(p.relative_to(root)): sha(p) for p in sorted(sources)}
    binary_hash = sha(binary)
    run = root / 'data/coupling-validation/runs' / str(uuid.uuid4())
    run.mkdir(parents=True)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.monotonic()
    result = subprocess.run([str(binary)], cwd=root, capture_output=True, timeout=180)
    wall = time.monotonic() - start
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    (run / 'stdout.json').write_bytes(result.stdout)
    (run / 'stderr.log').write_bytes(result.stderr)
    assert result.returncode == 0, result.stderr.decode()
    example = json.loads(result.stdout)
    assert example['schema'] == 'hemo-closed-circulation-workflow-v1'
    assert example['data_kind'] == 'synthetic_fixture' and example['external_publication'] is False
    assert example['cells'] == 24 and len(example['cases']) == 2
    summaries = []
    for case in example['cases']:
        samples = case['samples']
        assert len(samples) == 81 and len(case['interval_reports']) == 80
        assert case['steps'] > 0 and case['attempts'] >= case['steps']
        max_total = max_port = max_ledger = 0.0
        for sample in samples:
            volumes = sample['compartment_volumes_m3']
            cells = sample['arterial_cells_area_m2_flow_m3_s']
            assert len(volumes) == len(sample['compartment_pressures_pa']) == 8
            assert len(cells) == example['cells']
            assert all(math.isfinite(v) and v > 0 for v in volumes)
            assert all(math.isfinite(a) and a > 0 and math.isfinite(q) for a, q in cells)
            vessel = sum(a for a, q in cells) * example['vessel_length_m'] / len(cells)
            assert abs(vessel - sample['vessel_volume_m3']) < 1e-18
            total = sum(volumes) + vessel
            assert abs(total - sample['total_volume_m3']) < 1e-17
            max_total = max(max_total, abs(total - case['initial_total_volume_m3']))
            for port, resistance in zip(sample['ports'], example['port_resistances_mmhg_s_per_ml'], strict=True):
                assert not port['blocked']
                pressure = sample['compartment_pressures_pa'][port['compartment']]
                assert pressure == port['compartment_pressure_pa']
                q = port['outward_flow_m3_s']
                r = resistance['outward' if q >= 0 else 'inward'] * 133.322387415 * 1e6
                residual = port['vessel_pressure_pa'] - pressure - r * q
                max_port = max(max_port, abs(residual))
        integral = 0.0
        for i, (left, right) in enumerate(zip(samples, samples[1:])):
            dt = right['time_seconds'] - left['time_seconds']
            assert 0 < dt < 0.010000001
            integral -= 0.5 * dt * (left['ports'][0]['outward_flow_m3_s'] + right['ports'][0]['outward_flow_m3_s'])
            report = case['interval_reports'][i]
            circuit_change = sum(right['compartment_volumes_m3']) - sum(left['compartment_volumes_m3'])
            assert abs(circuit_change - report['circuit_volume_change_m3']) < 1e-17
            max_ledger = max(max_ledger, abs(circuit_change + report['network_external_volume_in_m3']))
            assert abs(report['network_volume_balance_error_m3']) < 1e-15
            assert abs(report['total_volume_balance_error_m3']) < 1e-15
        duration = samples[-1]['time_seconds'] - samples[0]['time_seconds']
        assert abs(duration - example['period_seconds']) < 1e-10
        mean = integral / duration
        assert abs(mean - case['sampled_mean_aortic_inflow_m3_s']) < 1e-16
        assert max_total < 1e-12 and max_ledger < 1e-15 and max_port < 1e-5
        endpoint = max(abs(b-a) for a, b in zip(samples[0]['compartment_volumes_m3'], samples[-1]['compartment_volumes_m3']))
        assert abs(endpoint - case['cycle_endpoint_max_compartment_change_m3']) < 1e-17
        pressures = [s['ports'][0]['vessel_pressure_pa'] for s in samples]
        summaries.append({'resistance_multiplier': case['distributed_resistance_multiplier'],
                          'mean_aortic_inflow_m3_s': mean, 'aortic_pulse_pressure_pa': max(pressures)-min(pressures),
                          'maximum_total_volume_error_m3': max_total, 'maximum_exchange_ledger_error_m3': max_ledger,
                          'maximum_port_pressure_residual_pa': max_port,
                          'cycle_endpoint_max_compartment_change_m3': endpoint})
    assert summaries[0]['resistance_multiplier'] == 1 and summaries[1]['resistance_multiplier'] == 250
    assert 0 < summaries[1]['mean_aortic_inflow_m3_s'] < 0.97 * summaries[0]['mean_aortic_inflow_m3_s']
    refinement = example['time_refinement']
    states = [x['final_compartment_volumes_m3'] + x['final_cell_volumes_m3'] for x in refinement]
    errors = [max(abs(a-b) for a, b in zip(state, states[-1], strict=True)) for state in states[:-1]]
    assert errors[1] < 0.6 * errors[0] and errors[2] < 0.6 * errors[1]
    assert sha(binary) == binary_hash and all(sha(root/p) == h for p, h in hashes.items())
    record = {'schema': 'hemo-coupling-workflow-validation-v1', 'recorded_utc': datetime.datetime.now(datetime.timezone.utc).isoformat(),
              'example': example, 'independent_consistency_checks': summaries, 'time_refinement_max_volume_errors_m3': errors,
              'local_run_directory': str(run.relative_to(root)), 'source_sha256': hashes, 'binary_sha256': binary_hash,
              'artifact_sha256': {str(p.relative_to(root)): sha(p) for p in [run/'stdout.json', run/'stderr.log']},
              'process': {'exit_code': result.returncode, 'wall_seconds': wall, 'user_cpu_seconds': after.ru_utime-before.ru_utime,
                          'system_cpu_seconds': after.ru_stime-before.ru_stime,
                          'peak_rss_bytes': after.ru_maxrss*(1 if platform.system() == 'Darwin' else 1024)},
              'host': {'os': platform.system(), 'kernel': platform.release(), 'architecture': platform.machine()},
              'limitations': ['Synthetic parameterized circuit and tube, not patient accuracy evidence or an independently acquired dataset.',
                              'Independent arithmetic checks verify recorded conservation, interface residuals, and means; they are not an independent flow solver.',
                              'Fixed-grid time refinement uses the finest numerical solution as reference; no global second-order or continuum-error claim.',
                              'No 3D surrogate, twin/API selection of coupled circulation, patient calibration, or hard real-time guarantee.']}
    destination = args.output if args.output.is_absolute() else root / args.output
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(record, indent=2)+'\n')
    print(json.dumps({'output': str(destination), 'cases': summaries, 'time_refinement_errors_m3': errors, 'wall_seconds': wall}, indent=2))


if __name__ == '__main__':
    main()
