#!/usr/bin/env python3
"""Independent arithmetic checks for the native synthetic multiport workflow."""
import argparse
import hashlib
import json
import math
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def read(path):
    return json.loads(path.read_text())


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--native', type=Path, required=True)
    parser.add_argument('--repeat', type=Path, required=True)
    parser.add_argument('--legacy', type=Path, required=True)
    parser.add_argument('--baseline', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    assert not args.output.exists()
    data = read(args.native)
    assert data == read(args.repeat), 'native workflow repeat changed'
    assert read(args.legacy) == read(args.baseline), 'prechange cardiac workflow changed'
    original = Path('docs/evidence/coupling-workflow.json')
    assert read(args.legacy) == read(original)['example'], 'original frozen cardiac workflow changed'
    assert data['schema'] == 'hemo-rigid-multiport-workflow-v1'
    assert data['data_kind'] == 'synthetic_resistor_fixture'
    assert not data['domain_is_3d_solver'] and not data['external_publication']
    assert data['domain_network_nodes'] == [1, 2] and data['circuit_network_nodes'] == [0, 3]
    assert data['domain_port_ids'] == [101, 202] and len(data['cases']) == 2
    summaries = []
    checks = 0
    for case in data['cases']:
        samples = case['samples']
        assert len(samples) == 81 and len(case['reports']) == 80
        assert case['warmup_steps'] > 0 and case['warmup_attempts'] >= case['warmup_steps']
        assert samples[0]['time_seconds'] == case['warmup_seconds'] == 3.2
        max_volume = max_pressure = max_ledger = 0.
        for row in samples:
            volumes = row['compartment_volumes_m3']
            pressures = row['compartment_pressures_pa']
            assert len(volumes) == len(pressures) == 8
            assert all(math.isfinite(v) and v > 0 for v in volumes)
            assert all(math.isfinite(p) for p in pressures)
            ports = {p['network_node']: p for p in row['ports']}
            assert len(row['ports']) == len(ports) == 4 and set(ports) == {0, 1, 2, 3}
            for p in ports.values():
                assert all(math.isfinite(p[k]) for k in ['pressure_pa', 'area_m2', 'outward_flow_m3_s'])
                assert p['area_m2'] > 0
            assert ports[1]['outward_flow_m3_s'] + ports[2]['outward_flow_m3_s'] == 0.
            error = abs(ports[1]['pressure_pa'] - ports[2]['pressure_pa'] -
                        case['domain_resistance_pa_s_m3'] * ports[1]['outward_flow_m3_s'])
            max_pressure = max(max_pressure, error)
            assert error < 2e-5
            for node, compartment, resistance in zip(data['circuit_network_nodes'],
                    data['circuit_compartments'], data['circuit_resistances_pa_s_m3'], strict=True):
                p = ports[node]
                r = resistance[0 if p['outward_flow_m3_s'] >= 0 else 1]
                error = abs(p['pressure_pa']-pressures[compartment]-r*p['outward_flow_m3_s'])
                max_pressure = max(max_pressure, error)
                assert error < 2e-5
            vessel = 0.
            assert len(row['segments']) == 2
            for segment in row['segments']:
                cells = segment['cells_area_m2_flow_m3_s']
                assert len(cells) == 16 and segment['length_m'] == .25
                assert all(math.isfinite(a) and a > 0 and math.isfinite(q) for a, q in cells)
                vessel += sum(a for a, _ in cells) * segment['length_m'] / len(cells)
            assert abs(vessel-row['vessel_volume_m3']) < 1e-17
            total = vessel + sum(volumes)
            assert abs(total-row['total_volume_m3']) < 1e-17
            max_volume = max(max_volume, abs(total-case['initial_total_volume_m3']))
            assert max_volume < 1e-13
            checks += 11
        aortic_integral = domain_integral = 0.
        for i, (a, b) in enumerate(zip(samples, samples[1:])):
            dt = b['time_seconds']-a['time_seconds']
            assert 0 < dt < .010000001
            pa = {p['network_node']: p for p in a['ports']}
            pb = {p['network_node']: p for p in b['ports']}
            aortic_integral -= .5*dt*(pa[0]['outward_flow_m3_s']+pb[0]['outward_flow_m3_s'])
            domain_integral += .5*dt*(pa[1]['outward_flow_m3_s']+pb[1]['outward_flow_m3_s'])
            report = case['reports'][i]
            assert report['steps'] > 0 and report['attempts'] >= report['steps']
            change = sum(b['compartment_volumes_m3'])-sum(a['compartment_volumes_m3'])
            assert abs(change-report['circuit_volume_change_m3']) < 1e-17
            error = abs(change+report['network_external_volume_in_m3'])
            max_ledger = max(max_ledger, error)
            assert error < 1e-14 and abs(report['network_volume_balance_error_m3']) < 1e-14
            checks += 4
        duration = samples[-1]['time_seconds']-samples[0]['time_seconds']
        assert abs(duration-.8) < 1e-12
        assert aortic_integral > 0 and domain_integral > 0
        summaries.append({'resistance_pa_s_m3': case['domain_resistance_pa_s_m3'],
            'maximum_total_volume_error_m3': max_volume, 'maximum_port_pressure_residual_pa': max_pressure,
            'maximum_exchange_ledger_error_m3': max_ledger,
            'sampled_mean_aortic_inflow_m3_s': aortic_integral/duration,
            'sampled_mean_domain_inflow_m3_s': domain_integral/duration,
            'cycle_endpoint_compartment_change_m3': max(abs(a-b) for a, b in
                zip(samples[0]['compartment_volumes_m3'], samples[-1]['compartment_volumes_m3'], strict=True))})
    assert summaries[1]['resistance_pa_s_m3'] > summaries[0]['resistance_pa_s_m3']
    assert summaries[1]['sampled_mean_aortic_inflow_m3_s'] < .97*summaries[0]['sampled_mean_aortic_inflow_m3_s']
    states = []
    for refinement in data['time_refinement']:
        row = refinement['sample']
        assert row['time_seconds'] == .1
        expected_steps = .1/refinement['maximum_step_seconds']
        assert abs(refinement['steps']-expected_steps) <= 1
        assert refinement['attempts'] == refinement['steps']
        states.append(row['compartment_volumes_m3'] + [a*s['length_m']/len(s['cells_area_m2_flow_m3_s'])
            for s in row['segments'] for a, _ in s['cells_area_m2_flow_m3_s']])
    assert len(states) == 4
    errors = [max(abs(a-b) for a, b in zip(s, states[-1], strict=True)) for s in states[:-1]]
    assert errors[1] < .7*errors[0] and errors[2] < .7*errors[1]
    result = {'schema': 'hemo-multiport-independent-audit-v1', 'passed': True,
              'arithmetic_checks': checks, 'summaries': summaries, 'time_refinement_volume_errors_m3': errors,
              'native_repeat_exact': True, 'prechange_cardiac_workflow_exact': True,
              'original_cardiac_workflow_exact': True, 'script_sha256': sha(Path(__file__)),
              'input_sha256': {str(p): sha(p) for p in [args.native, args.repeat, args.legacy, args.baseline, original]},
              'independent_cfd_solution': False, 'trained_3d_model': False, 'scientific_acceptance': False,
              'full_system_complete': False}
    with args.output.open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps(result, allow_nan=False))


if __name__ == '__main__':
    main()
