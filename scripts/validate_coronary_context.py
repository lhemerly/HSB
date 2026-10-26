#!/usr/bin/env python3
"""Check bounded return topology, descriptors, latent reach and label exclusion."""
import argparse
import copy
import json
from pathlib import Path
import shutil

import numpy as np
import torch

import coronary_context_graph as context
import train_coronary_boundary as pipeline
from prepare_coronary_reference import sha


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    args.output.mkdir(parents=True, exist_ok=False)
    shutil.copyfile(__file__, args.output/'validate_script.py')
    torch.set_num_threads(4); torch.manual_seed(713)
    torch.use_deterministic_algorithms(True)
    checks = []

    def rejects(name, operation):
        try:
            operation()
        except AssertionError:
            checks.append(name)
        else:
            raise AssertionError('accepted invalid context: '+name)

    d = np.array([[1., 8.], [2., 8.], [2., 4.], [7., 2.], [8., 1.]])
    norm = {'position_scale': .1, 'velocity_scale': 2., 'pressure_scale': 20.,
            'source_dt_scale': .1, 'pressure_gauge_mode': 'time_dependent_offset_invariant'}
    bounded = norm | {'boundary_context': {'mode': 'local_return', 'return_neighbors': 2}}
    original = context.edges(d, norm)
    expected_forward = [(p+5, n) for p in range(2) for n in range(5)]
    assert original.tolist() == [list(e) for e in expected_forward]
    pairs = context.edges(d, bounded)
    assert set(map(tuple, pairs)) == set(expected_forward+[(0, 5), (1, 5), (4, 6), (3, 6)])
    np.testing.assert_array_equal(pairs, context.edges(d, bounded))
    checks += ['forward_edges_preserved', 'independent_nearest_geometry_with_stable_ties', 'deterministic_topology']
    all_nodes = context.edges(d, norm | {'boundary_context': {'mode': 'local_return', 'return_neighbors': 1024}})
    assert len(all_nodes) == 20 and len(np.unique(all_nodes, axis=0)) == 20
    checks.append('small_graph_budget_is_capped_by_interior_size')
    large = context.edges(np.arange(1, 8193, dtype=float)[:, None],
                          norm | {'boundary_context': {'mode': 'local_return', 'return_neighbors': 1024}})
    assert np.count_nonzero(large[:, 1] == 8192) == 1024
    checks.append('native_indegree_limit_preserved_at_largest_sample')
    for value in [{'mode': 'unknown'}, {'mode': 'send_only', 'return_neighbors': 2},
                  {'mode': 'local_return'}, {'mode': 'local_return', 'return_neighbors': 0},
                  {'mode': 'local_return', 'return_neighbors': 1025},
                  {'mode': 'local_return', 'return_neighbors': True}]:
        rejects('reject_configuration_'+str(value), lambda value=value: context.edges(d, norm | {'boundary_context': value}))
    for name, bad in [('negative', -d), ('zero', np.zeros_like(d)), ('nan', d*np.nan),
                      ('infinite', d*np.inf), ('empty', d[:0]),
                      ('too_many_nodes', np.ones((8193, 2))), ('too_many_ports', np.ones((5, 33)))]:
        rejects('reject_distances_'+name, lambda bad=bad: context.edges(bad, bounded))

    directions = np.arange(30, dtype=float).reshape(5, 2, 3)+1
    directions /= np.linalg.norm(directions, axis=2, keepdims=True)
    descriptor_pairs = np.array([[5, 0], [0, 5], [6, 3], [3, 6], [0, 1]])
    values = context.descriptors(descriptor_pairs, 5, d, directions, .1)
    np.testing.assert_array_equal(values[0], values[1])
    np.testing.assert_array_equal(values[2], values[3])
    np.testing.assert_array_equal(values[4], np.zeros(4))
    np.testing.assert_array_equal(values[0], np.array([.1, *directions[0, 0]], dtype=np.float32))
    checks.append('return_descriptors_keep_port_gradient_convention')

    case = {'positions': np.array([[i*.01, (i%2)*.003, 0.] for i in range(5)]),
            'inlet': 0, 'outlets': np.array([1]), 'area': np.array([.001, .002]),
            'geometry': {'port_centroids_source': np.array([[-1., 0., 0.], [6., 0., 0.]]),
                         'port_normals': np.array([[-1., 0., 0.], [1., 0., 0.]]),
                         'wall_distance_source': np.ones(5), 'port_distance_source': d,
                         'mesh_edges': np.array([(i, j) for i in range(5) for j in range(5) if abs(i-j) == 1]),
                         'source_step_interval': .1},
            'directions': np.tile([1., 0., 0., 0., 1., 0.], (5, 1)), 'port_directions': directions,
            'frames': [2], 'speed': np.array([1., 2., 3.]),
            'outlet_pressure': np.array([[10.], [20.], [30.]]), 'p_ref': np.array([10., 20., 30.]),
            'truth': np.ones((3, 5, 4)), 'regions': [{'weights': np.ones(5)}]}
    legacy = pipeline.graph(case, norm); returned = pipeline.graph(case, bounded)
    assert len(returned['edges']) == len(legacy['edges'])+4
    for graph in [legacy, returned]:
        for row, (a, b) in enumerate(graph['edges']):
            displacement = (graph['positions'][a]-graph['positions'][b])/.1
            np.testing.assert_array_equal(graph['attributes'][row, :4],
                np.array([*displacement, np.linalg.norm(displacement)], dtype=np.float32))
    checks.append('full_graph_displacement_has_correct_return_orientation')
    poisoned = copy.deepcopy(case); poisoned['truth'][:] = np.nan
    poisoned['regions'] = [{'weights': np.full(5, np.nan)}]
    poisoned.pop('truth')
    changed = pipeline.graph(poisoned, bounded)
    for key in ['positions', 'static', 'edges', 'index', 'attributes']:
        np.testing.assert_array_equal(returned[key], changed[key])
    np.testing.assert_array_equal(pipeline.features(case, returned, 2, bounded),
                                  pipeline.features(poisoned, changed, 2, bounded))
    checks.append('graph_and_inputs_exclude_labels_and_regions')

    model = pipeline.Model(8, 2, 28, 8).eval()
    def states(graph, perturb):
        nodes = pipeline.features(case, graph, 2, bounded).clone()
        if perturb:
            nodes[0, 6] += .25  # A geometric wall-distance input at one interior node.
        nodes = model.node_encoder(nodes); latent = model.edge_encoder(graph['attributes'])
        result = []
        for e, m in zip(model.edge_updates, model.node_updates, strict=True):
            delta = e(torch.cat([nodes[graph['index'][:, 0]], nodes[graph['index'][:, 1]], latent], dim=1))
            incoming = torch.zeros_like(nodes).index_add_(0, graph['index'][:, 1], delta)
            nodes = nodes+m(torch.cat([nodes, incoming], dim=1)); latent = latent+delta
            result.append(nodes.detach().numpy())
        return result
    a, b = states(legacy, False), states(legacy, True)
    np.testing.assert_array_equal(a[0][5:], b[0][5:])
    np.testing.assert_array_equal(a[1][4], b[1][4])
    c, e = states(returned, False), states(returned, True)
    at_port = float(np.max(np.abs(c[0][5]-e[0][5])))
    at_remote = float(np.max(np.abs(c[1][4]-e[1][4])))
    assert at_port > 1e-6 and at_remote > 1e-6
    checks += ['legacy_anchor_cannot_receive_interior_context', 'return_path_reaches_anchor_then_remote_interior']

    record = {'passed': True, 'checks': checks, 'latent_perturbation_at_port': at_port,
              'latent_perturbation_at_remote_node': at_remote,
              'source_sha256': {str(Path('scripts')/p): sha(Path('scripts')/p) for p in
                  ['coronary_context_graph.py', 'train_coronary_boundary.py', 'validate_coronary_context.py']},
              'field_labels_used_as_inputs': False, 'scientific_acceptance': False}
    pipeline.save(args.output/'validation.json', record)
    print(json.dumps({'passed': True, 'checks': len(checks), 'latent_port_change': at_port,
                      'latent_remote_change': at_remote}))


if __name__ == '__main__':
    main()
