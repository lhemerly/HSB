#!/usr/bin/env python3
"""Authored interface, information-flow and sampling quadrature checks."""
import argparse
import copy
import itertools
import json
from pathlib import Path
import tempfile

import numpy as np
import torch

import coronary_case_data as data
import coronary_stratified_sample as sampling
import coronary_response_operator as response


def fixture():
    n, ports = 6, 3
    rng = np.random.default_rng(13)
    edges = np.array(sorted([[i, j] for i in range(n) for j in range(n) if i != j]), dtype=np.int64)
    direction = rng.normal(size=(n, ports, 3)); direction /= np.linalg.norm(direction, axis=2, keepdims=True)
    radial = rng.normal(size=(n, 3)); radial /= np.linalg.norm(radial, axis=1, keepdims=True)
    geometry = {'positions_m': rng.normal(size=(n, 3))*.01, 'volume_node_ids': np.arange(n),
                'mesh_edges': edges, 'integration_weight_m3': np.arange(1, n+1)*1e-8,
                'port_labels': np.array([2, 3, 4]), 'port_positions_m': np.array([[0., 0., 0.], [.02, 0., .03], [0., .04, .02]]),
                'port_normals': np.array([[0., 0., -1.], [1., 0., 0.], [0., 1., 0.]]),
                'port_area_m2': np.array([3., 2., 1.])*1e-5, 'port_is_inlet': np.array([True, False, False]),
                'port_distance_m': rng.uniform(.01, .1, (n, ports)), 'port_gradient_direction': direction,
                'nearest_wall_vertex_distance_m': rng.uniform(.001, .01, n),
                'nearest_wall_vertex_direction': radial, 'source_step_interval': np.array(.005)}
    conditions = {'inlet_outward_flow_m3_s': np.arange(1., 9.)*-1e-6,
                  'outlet_pressure_pa': np.arange(16.).reshape(8, 2)*4+10000,
                  'outlet_labels': np.array([3, 4]), 'source_steps': np.arange(100, 140, 5)}
    norm = {'position_scale': .1, 'velocity_scale': .2, 'pressure_scale': 100.,
            'source_dt_scale': .005, 'pressure_gauge_mode': 'time_dependent_offset_invariant'}
    return geometry, conditions, norm


def checks():
    names = []

    def reject(name, f):
        try:
            f()
        except (ValueError, TypeError, IndexError):
            names.append(name)
        else:
            raise AssertionError(name)

    counts = np.array([3, 5]); quota = sampling.allocate(counts, 4, 1)
    np.testing.assert_array_equal(quota, [2, 2]); names.append('integer_largest_remainder_allocation')
    for total in range(2, 9):
        q = sampling.allocate(counts, total, 1)
        assert q.sum() == total and np.all(q >= 1) and np.all(q <= counts)
    names.append('all_small_capacity_boundaries')
    # Exhaust all possible uniform within-stratum samples: HT numerator and
    # denominator totals are unbiased; their ratio is NOT claimed unbiased.
    nodal = np.arange(1., 9.); signal = np.arange(8.)**2
    totals, integrals = [], []
    for left in itertools.combinations(range(3), 2):
        for right in itertools.combinations(range(3, 8), 2):
            ids = np.array(left+right); probability = np.array([2/3]*2+[2/5]*2)
            totals.append(np.sum(nodal[ids]/probability))
            integrals.append(np.sum(nodal[ids]*signal[ids]/probability))
    np.testing.assert_allclose(np.mean(totals), nodal.sum(), rtol=0, atol=1e-13)
    np.testing.assert_allclose(np.mean(integrals), np.dot(nodal, signal), rtol=0, atol=1e-12)
    names.append('exhaustive_30_sample_inclusion_weight_integrals')
    owner = np.array([3]*3+[4]*5); interior = np.arange(8); labels = np.array([3, 4])
    a = sampling.sample(interior, owner, labels, 4, 1, 12)
    b = sampling.sample(interior, owner, labels, 4, 1, 12)
    for x, y in zip(a, b, strict=True): np.testing.assert_array_equal(x, y)
    np.testing.assert_array_equal(a[1], np.where(owner[a[0]] == 3, 2/3, 2/5))
    names.append('deterministic_uniform_stratum_selection_and_probabilities')
    for value in [(counts, 1, 1), (counts, 9, 1), (counts, 8, 4), (counts.astype(float), 4, 1),
                  (np.array([2**63], dtype=np.uint64), 4, 1), (counts, True, 1)]:
        reject('sampling_capacity_'+str(value), lambda value=value: sampling.allocate(*value))
    reject('sampling_unordered_population', lambda: sampling.sample(interior[::-1], owner, labels, 4, 1))
    reject('sampling_uncovered_stratum', lambda: sampling.sample(interior, owner, np.array([3]), 4, 1))
    reject('sampling_invalid_seed', lambda: sampling.sample(interior, owner, labels, 4, 1, -1))
    p = np.array([[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]])
    np.testing.assert_allclose(sampling.nodal_volumes(p, np.array([[0, 1, 2, 3]])), np.full(4, 1/24))
    names.append('analytic_lumped_tetrahedral_quadrature')
    reject('singular_tetrahedral_quadrature', lambda: sampling.nodal_volumes(p, np.array([[0, 1, 2, 2]])))

    g, c, norm = fixture(); geometry = data.Geometry(g)
    before = geometry.arrays['positions_m'].copy(); g['positions_m'] += 10
    np.testing.assert_array_equal(geometry.arrays['positions_m'], before)
    reject('readonly_geometry_arrays', lambda: geometry.arrays['positions_m'].__setitem__((0, 0), 4.))
    names.append('geometry_owns_input_copies')
    g, _, _ = fixture()
    mutations = [('unknown_target_key', lambda d: d.update(truth=np.ones(1))),
                 ('negative_distance', lambda d: d['port_distance_m'].__setitem__((0, 0), -1.)),
                 ('nan_position', lambda d: d['positions_m'].__setitem__((0, 0), np.nan)),
                 ('duplicate_ids', lambda d: d['volume_node_ids'].__setitem__(1, 0)),
                 ('nonunit_normal', lambda d: d['port_normals'].__setitem__((0, 0), 2.)),
                 ('two_inlets', lambda d: d['port_is_inlet'].__setitem__(1, True)),
                 ('missing_reverse_edge', lambda d: d.update(mesh_edges=d['mesh_edges'][1:])),
                 ('nonpositive_weight', lambda d: d['integration_weight_m3'].__setitem__(0, 0.))]
    for name, change in mutations:
        bad = copy.deepcopy(g); change(bad); reject(name, lambda bad=bad: data.Geometry(bad))
    case = data.build_inputs(data.Geometry(g), c, 'fixture')
    graph = response.prepare_graph(case, norm)
    fields = np.arange(8*6*4, dtype=float).reshape(8, 6, 4)
    weights = np.array([[1., 1., 1., 0., 0., 0.], [0., 0., 0., 1., 1., 1.]])
    trained = data.attach_targets(case, fields, c['source_steps'], g['volume_node_ids'], weights, ['a', 'b'], 'authored')
    assert 'truth' not in case and 'regions' not in case
    changed = data.attach_targets(case, fields*100, c['source_steps'], g['volume_node_ids'], weights[::-1], ['x', 'y'], 'other')
    for other in [trained, changed, dict(case, case='different_name')]:
        other_graph = response.prepare_graph(other, norm)
        for key in ['nodes', 'attributes', 'index', 'port_edge_index']:
            np.testing.assert_array_equal(graph[key], other_graph[key])
    names.append('targets_regions_and_case_ids_cannot_change_inference_graph')
    np.testing.assert_allclose(trained['truth'][:, :, :3]@trained['basis'].T, fields[:, :, :3], rtol=0, atol=1e-12)
    names.append('target_vector_basis_covariance')
    reject('target_identity', lambda: data.attach_targets(case, fields, c['source_steps'], g['volume_node_ids'][::-1], weights, ['a', 'b'], 'x'))
    reject('target_time_identity', lambda: data.attach_targets(case, fields, c['source_steps']+1, g['volume_node_ids'], weights, ['a', 'b'], 'x'))
    reject('training_only_target_attachment', lambda: data.attach_targets(dict(case, split='validation'), fields, c['source_steps'], g['volume_node_ids'], weights, ['a', 'b'], 'x'))
    reject('empty_region', lambda: data.attach_targets(case, fields, c['source_steps'], g['volume_node_ids'], weights*0, ['a', 'b'], 'x'))
    for name, bad in [('wrong_port_order', dict(c, outlet_labels=c['outlet_labels'][::-1])),
                      ('irregular_steps', dict(c, source_steps=np.array([0, 1, 3, 4, 5, 6, 7, 8]))),
                      ('unallowed_interior_condition', dict(c, interior_pressure=fields))]:
        reject(name, lambda bad=bad: data.build_inputs(data.Geometry(g), bad, 'fixture'))
    gauge = np.arange(8.)*128
    shifted = data.build_inputs(data.Geometry(g), dict(c, outlet_pressure_pa=c['outlet_pressure_pa']+gauge[:, None]), 'fixture')
    for x, y in zip(response.conditions(case, norm), response.conditions(shifted, norm), strict=True):
        np.testing.assert_array_equal(x, y)
    np.testing.assert_allclose(shifted['p_base']-case['p_base'], np.repeat(gauge[:, None], 6, axis=1), rtol=0, atol=5e-12)
    names.append('time_dependent_pressure_gauge_contract')
    rotation = np.array([[0., 1., 0.], [-1., 0., 0.], [0., 0., 1.]])
    moved = copy.deepcopy(g)
    for key in ['positions_m', 'port_positions_m']:
        moved[key] = moved[key]@rotation+np.array([.2, -.1, .4])
    for key in ['port_normals', 'port_gradient_direction', 'nearest_wall_vertex_direction']:
        moved[key] = moved[key]@rotation
    moved_graph = response.prepare_graph(data.build_inputs(data.Geometry(moved), c, 'moved'), norm)
    for key in ['nodes', 'attributes']:
        np.testing.assert_allclose(moved_graph[key], graph[key], rtol=1e-6, atol=1e-6)
    names.append('rigid_motion_geometry_frame_invariance')

    with tempfile.TemporaryDirectory(prefix='hemo-case-data-') as directory:
        directory = Path(directory)
        np.savez_compressed(directory/'geometry.npz', **g)
        np.savez_compressed(directory/'conditions.npz', **c)
        np.savez_compressed(directory/'targets.npz', fields_declared_si=fields, source_steps=c['source_steps'], volume_node_ids=g['volume_node_ids'])
        np.savez_compressed(directory/'regions.npz', weights=weights, names=['a', 'b'], volume_node_ids=g['volume_node_ids'])
        record = {'schema': data.SCHEMA, 'split': 'train', 'case': 'fixture', 'source_units_status': 'declared_unverified',
                  'output_sha256': {p.name: data.sha(p) for p in directory.iterdir()}}
        (directory/'preparation.json').write_text(json.dumps(record))
        loaded = data.load_case(directory, with_training_targets=True)
        np.testing.assert_array_equal(loaded['truth'], trained['truth'])
        (directory/'targets.npz').write_bytes(b'unreadable and intentionally tampered test target')
        inputs_only = data.load_case(directory)
        np.testing.assert_array_equal(inputs_only['positions'], case['positions'])
        assert 'truth' not in inputs_only and 'targets.npz' not in inputs_only['source_sha256']
        reject('target_digest_when_explicitly_requested', lambda: data.load_case(directory, with_training_targets=True))
        names.append('input_only_loading_never_opens_targets')
    return names


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); torch.set_num_threads(4)
    result = {'schema': 'hemo-coronary-case-data-checks-v1', 'passed': True, 'checks': checks(),
              'source_sha256': {str(p): data.sha(p) for p in [Path(__file__), Path('scripts/coronary_case_data.py'), Path('scripts/coronary_stratified_sample.py')]},
              'scientific_acceptance': False}
    args.output.parent.mkdir(parents=True, exist_ok=True)
    with args.output.open('x') as stream: json.dump(result, stream, indent=2); stream.write('\n')
    print(json.dumps({'passed': True, 'checks': len(result['checks'])}))
