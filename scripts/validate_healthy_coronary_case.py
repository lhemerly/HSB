#!/usr/bin/env python3
"""Independent stratified-case audit and four-case training-interface smoke check.

No model fit, candidate selection, validation or reserved evaluation is performed.
"""
import argparse
import copy
import json
from pathlib import Path
import shutil
import time

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra
import torch

import coronary_case_data as data
import coronary_response_operator as response
import diagnose_coronary_representation as diagnostic
import train_coronary_boundary as pipeline
import train_coronary_response as training
from validate_coronary_response import reference_kernels, explicit_contraction


def save(path, obj):
    with path.open('x') as stream:
        json.dump(obj, stream, indent=2, allow_nan=False); stream.write('\n')


def audit(root, out):
    out.mkdir(parents=True, exist_ok=False); start = time.monotonic()
    paths = [Path(__file__), Path('scripts/coronary_case_data.py'), Path('scripts/coronary_stratified_sample.py'),
             Path('scripts/prepare_healthy_coronary_case.py'), Path('scripts/coronary_response_operator.py'),
             Path('scripts/train_coronary_boundary.py'), Path('scripts/coronary_region_objective.py'),
             Path('scripts/validate_coronary_response.py')]
    sources = {str(p): data.sha(p) for p in paths}
    (out/'sources').mkdir()
    for p in paths: shutil.copyfile(p, out/'sources'/p.name)
    record = json.loads((root/'preparation.json').read_text()); record_hash = data.sha(root/'preparation.json')
    assert record['schema'] == data.SCHEMA and record['split'] == 'train'
    for p, digest in record['source_sha256'].items(): assert data.sha(p) == digest
    for p, digest in record['input_sha256'].items(): assert data.sha(p) == digest
    for p, digest in record['output_sha256'].items(): assert data.sha(root/p) == digest
    plan = json.loads((root/'sampling-contract.json').read_text())
    contract = json.loads((root/'geometry-contract.json').read_text())
    assert data.sha(root/'sampling-contract.json') == record['sampling_contract_sha256'] == contract['sampling_contract_sha256']
    assert data.sha(root/'geometry-contract.json') == record['geometry_contract_sha256']
    assert not plan['target_arrays_loaded'] and not plan['boundary_traces_loaded']
    assert not contract['target_arrays_loaded'] and not contract['boundary_traces_loaded']
    assert contract['native_invariant_files_exact'] == 82
    checks = ['source_input_output_and_stage_contract_hashes']
    original = Path('data/coronary-healthy-validation/prepared-v5')
    prep = json.loads((original/'preparation.json').read_text())
    with np.load(original/'mesh.npz', allow_pickle=False) as m:
        points, cells, faces, labels, old_sample = [m[k] for k in [
            'positions', 'cells', 'boundary_faces', 'boundary_labels', 'sampled_interior_nodes']]
    with np.load(root/'sampling.npz', allow_pickle=False) as s:
        sample, probability, owner, interior, lumped = [s[k] for k in [
            'volume_node_ids', 'inclusion_probability', 'owner_outlet_label', 'interior_nodes', 'full_nodal_volume_source_cubed']]
    n = len(points); assert n == 701795
    np.testing.assert_array_equal(interior, np.setdiff1d(np.arange(n), np.unique(faces)))
    assert np.all(sample[1:] > sample[:-1]) and np.isin(sample, interior).all()
    # Independently derive owner by column argmin over all outlet distances.
    port_labels = [p['label'] for p in prep['ports']]
    outlet_labels = np.array([p['label'] for p in prep['ports'] if not p['is_inlet']])
    distance_columns = np.column_stack([np.fromfile(root/'native'/f'group-{label}-distances.f64', dtype='<f8')
                                       for label in outlet_labels])
    np.testing.assert_array_equal(owner, outlet_labels[np.argmin(distance_columns, axis=1)])
    del distance_columns
    counts = np.array([np.count_nonzero(owner[interior] == label) for label in outlet_labels])
    # Fractional arithmetic here is independent of the integer allocator.
    desired = 32+(2048-32*len(counts))*(counts-32)/np.sum(counts-32)
    expected_quota = np.floor(desired).astype(int)
    remaining = 2048-int(expected_quota.sum())
    rank = sorted(range(len(counts)), key=lambda i: (-(desired[i]-np.floor(desired[i])), int(outlet_labels[i])))
    expected_quota[rank[:remaining]] += 1
    actual_quota = np.array([np.count_nonzero(owner[sample] == label) for label in outlet_labels])
    np.testing.assert_array_equal(actual_quota, expected_quota)
    assert len(sample) == 2048 and actual_quota.min() >= 32
    chosen = []
    for label, count, quota in zip(outlet_labels, counts, expected_quota, strict=True):
        population = interior[owner[interior] == label]
        rng = np.random.default_rng(np.random.SeedSequence([20261092, int(label)]))
        chosen.extend(rng.choice(population, int(quota), replace=False))
        np.testing.assert_array_equal(probability[owner[sample] == label], quota/count)
    np.testing.assert_array_equal(sample, np.sort(chosen))
    checks += ['independent_nearest_outlet_partition', 'independent_quota_and_probability_calculation',
               'deterministic_stratified_sample_identity']
    reference_volume = np.zeros(n)
    for begin in range(0, len(cells), 50000):
        chunk = cells[begin:begin+50000]; p = points[chunk]
        volume = np.abs(np.einsum('ij,ij->i', p[:, 1]-p[:, 0],
                                  np.cross(p[:, 2]-p[:, 0], p[:, 3]-p[:, 0])))/6
        for column in range(4): np.add.at(reference_volume, chunk[:, column], volume/4)
    np.testing.assert_allclose(lumped, reference_volume, rtol=3e-12, atol=1e-15)
    with np.load(root/'geometry.npz', allow_pickle=False) as f: geometry = {k: f[k] for k in f.files}
    np.testing.assert_allclose(geometry['integration_weight_m3'], reference_volume[sample]*1e-6/probability,
                               rtol=3e-12, atol=1e-20)
    points_m = points*.01
    np.testing.assert_array_equal(geometry['positions_m'], points_m[sample])
    checks.append('independent_cross_product_lumped_and_inclusion_weighted_volumes')
    wall = np.unique(faces[labels == prep['wall_label']]); minimum = []
    for begin in range(0, len(sample), 16):
        ids = sample[begin:begin+16]
        delta = points_m[ids, None]-points_m[wall][None]
        minimum.extend(np.sqrt(np.min(np.sum(delta*delta, axis=2), axis=1)))
    np.testing.assert_allclose(geometry['nearest_wall_vertex_distance_m'], minimum, rtol=3e-15, atol=1e-18)
    endpoint = points_m[sample]-geometry['nearest_wall_vertex_direction']*np.asarray(minimum)[:, None]
    # Each reported direction must terminate on an actual wall vertex.
    from scipy.spatial import cKDTree
    residual, _ = cKDTree(points_m[wall]).query(endpoint)
    assert residual.max() < 2e-15
    checks.append('brute_force_nearest_wall_vertex_distance_and_direction')
    offsets = np.fromfile(root/'native/offsets.u64', dtype='<u8').astype(np.int64)
    neighbours = np.fromfile(root/'native/neighbours.u32', dtype='<u4')
    lengths = np.fromfile(root/'native/lengths.f64', dtype='<f8')
    graph = csr_matrix((lengths, neighbours.astype(np.int32), offsets.astype(np.int32)), shape=(n, n))
    sampled_distance = np.fromfile(root/'native/group-0-distances.f64', dtype='<f8')
    np.testing.assert_allclose(sampled_distance, dijkstra(graph, indices=sample, min_only=True), rtol=3e-13, atol=2e-15)
    assignments = np.fromfile(root/'native/assignments.u32', dtype='<u4')
    source = np.fromfile(root/'native/group-0-sources.u32', dtype='<u4')
    np.testing.assert_array_equal(assignments, source)
    parent = np.fromfile(root/'native/group-0-predecessors.u32', dtype='<u4')
    np.testing.assert_array_equal(np.flatnonzero(parent == 2**32-1), sample)
    np.testing.assert_array_equal(source[sample], sample)
    rows = np.repeat(np.arange(n, dtype=np.uint64), np.diff(offsets))
    keys = rows*n+neighbours
    nonsource = np.flatnonzero(parent != 2**32-1); predecessor = parent[nonsource]
    assert np.all(predecessor < n) and np.all(sampled_distance[predecessor] < sampled_distance[nonsource])
    edge_keys = nonsource.astype(np.uint64)*n+predecessor
    selected_edge = np.searchsorted(keys, edge_keys); assert np.all(selected_edge < len(keys))
    np.testing.assert_array_equal(keys[selected_edge], edge_keys)
    np.testing.assert_array_equal(sampled_distance[predecessor]+lengths[selected_edge], sampled_distance[nonsource])
    np.testing.assert_array_equal(source[predecessor], source[nonsource])
    slots = np.full(n, -1, dtype=np.int64); slots[sample] = np.arange(len(sample))
    owned = slots[assignments]; assert np.all(owned >= 0)
    pairs = np.unique(owned[rows]*len(sample)+owned[neighbours])
    pairs = pairs[pairs//len(sample) != pairs % len(sample)]
    expected_edges = np.stack([pairs//len(sample), pairs % len(sample)], axis=1)
    np.testing.assert_array_equal(geometry['mesh_edges'], expected_edges)
    checks += ['new_sample_multisource_scipy_distances_and_predecessors', 'independent_new_sample_quotient']
    gradient_maximum = 0.
    for slot, label in enumerate(port_labels):
        distance = np.fromfile(root/'native'/f'group-{label}-distances.f64', dtype='<f8')
        gradient = np.fromfile(root/'native'/f'group-{label}-gradients.f64', dtype='<f8').reshape(-1, 3)
        reference = []
        for node in sample:
            sl = slice(offsets[node], offsets[node+1]); adjacent = neighbours[sl]
            unit = (points_m[adjacent]-points_m[node])/lengths[sl, None]
            reference.append(np.linalg.lstsq(unit, (distance[adjacent]-distance[node])/lengths[sl], rcond=None)[0])
        reference = np.array(reference)
        gradient_maximum = max(gradient_maximum, float(np.max(np.abs(reference-gradient))))
        np.testing.assert_allclose(gradient, reference, rtol=2e-10, atol=2e-11)
        np.testing.assert_array_equal(geometry['port_distance_m'][:, slot], distance[sample])
        magnitude = np.linalg.norm(gradient, axis=1, keepdims=True)
        expected = np.divide(gradient, magnitude, out=np.zeros_like(gradient), where=magnitude > 0)
        np.testing.assert_array_equal(geometry['port_gradient_direction'][:, slot], expected)
    checks.append('all_new_selected_port_gradients_against_numpy_svd')
    with np.load(root/'targets.npz', allow_pickle=False) as f: targets = {k: f[k] for k in f.files}
    with np.load(original/'sample.npz', allow_pickle=False) as f:
        overlap, old_index, new_index = np.intersect1d(old_sample, sample, return_indices=True)
        assert len(overlap) > 0
        np.testing.assert_array_equal(targets['fields_declared_si'][:, new_index], f['fields_source'][:, old_index]*[.01, .01, .01, .1])
    witness = json.loads((original/'native-fields.json').read_text())
    for array in witness['point_arrays']:
        value = np.fromfile(array['path'], dtype='<f8').reshape(n, array['components'])
        step = int(array['name'].split('_')[1]); frame = int(np.flatnonzero(targets['source_steps'] == step)[0])
        expected = value[sample]*(.01 if array['components'] == 3 else .1)
        actual = targets['fields_declared_si'][frame, :, :3] if array['components'] == 3 else targets['fields_declared_si'][frame, :, 3:]
        np.testing.assert_array_equal(actual, expected)
    assert targets['fields_declared_si'].shape == (201, 2048, 4) and np.isfinite(targets['fields_declared_si']).all()
    with np.load(root/'conditions.npz', allow_pickle=False) as c, np.load(original/'conditions.npz', allow_pickle=False) as old:
        np.testing.assert_array_equal(c['inlet_outward_flow_m3_s'], old['inlet_outward_flow_source']*1e-6)
        np.testing.assert_array_equal(c['outlet_pressure_pa'], old['outlet_pressure_source']*.1)
        np.testing.assert_array_equal(c['outlet_labels'], outlet_labels)
    checks += ['all_frame_overlap_with_frozen_reference', 'six_native_field_witnesses_on_new_sample',
               'boundary_conditions_preserved_with_explicit_scales']
    healthy_inputs = data.load_case(root)
    healthy = data.load_case(root, with_training_targets=True)
    with np.load(root/'regions.npz', allow_pickle=False) as r:
        for row, label in zip(r['weights'], outlet_labels, strict=True):
            np.testing.assert_array_equal(row, geometry['integration_weight_m3']*(owner[sample] == label))
    checks.append('all_25_geometric_region_weights_and_target_identities')
    print('Independent geometry, stratification, fields and boundary audit passed', flush=True)

    torch.set_num_threads(4); torch.manual_seed(20261026); torch.use_deterministic_algorithms(True)
    config, manifest, old_root = training.setup()
    old_cases = [training.load_case(item, old_root, config) for item in manifest['cases'] if item['split'] == 'train']
    assert len(old_cases) == 3
    for case in old_cases: diagnostic.training_regions(case, config)
    cases = old_cases+[healthy]; norm = pipeline.normalizer(cases)
    save(out/'normalization.json', norm)
    smoke = []
    for case in cases:
        weights, statistics = pipeline.regional.training_weights(case, norm)
        graph_input = response.prepare_graph(case, norm)
        condition = response.conditions(case, norm)
        target = case['truth'][case['frames']].copy(); target[:, :, 3] -= case['p_base'][case['frames']]
        target /= [norm['velocity_scale']]*3+[norm['pressure_scale']]
        assert np.isfinite(target).all() and np.isfinite(weights).all()
        smoke.append({'case': case['case'], 'nodes': graph_input['n'], 'ports': graph_input['ports'],
                      'edges': len(graph_input['edges']), 'regions': len(case['regions']),
                      'frames': len(case['frames']), 'node_channels': graph_input['nodes'].shape[1],
                      'edge_channels': graph_input['attributes'].shape[1], 'weight_statistics': statistics})
        if case is healthy:
            hgraph, hconditions, htarget, hweights = graph_input, condition, target, weights
    input_graph = response.prepare_graph(healthy_inputs, norm)
    for key in ['nodes', 'attributes', 'index', 'port_edge_index']:
        np.testing.assert_array_equal(input_graph[key], hgraph[key])
    model = response.ResponseModel(8, 1).eval()
    model_record = model.export(); save(out/'untrained-smoke-model.json', model_record)
    predicted = model(hgraph, *hconditions)
    loss = ((predicted-torch.from_numpy(htarget.astype(np.float32)))**2*torch.from_numpy(hweights)[None]).sum((1, 2)).mean()/4
    assert torch.isfinite(loss); loss.backward()
    gradients = [p.grad for p in model.parameters() if p.grad is not None]
    assert gradients and all(torch.isfinite(g).all() for g in gradients) and any(torch.count_nonzero(g) > 0 for g in gradients)
    with torch.inference_mode():
        restored = response.load_model(model_record)
        np.testing.assert_array_equal(restored(hgraph, *hconditions), predicted.detach())
        a, b, stages = reference_kernels(model_record, hgraph)
        kernels = model.kernels(hgraph)
        np.testing.assert_array_equal(a, kernels[0]); np.testing.assert_array_equal(b, kernels[1])
        independent = explicit_contraction(a.numpy(), b.numpy(), *(x.numpy() for x in hconditions))
        np.testing.assert_allclose(predicted.detach().numpy(), independent, rtol=2e-4, atol=2e-5)
    np.savez_compressed(out/'smoke-predictions.npz', normalized=predicted.detach().numpy(), independent_normalized=independent)
    checks += ['four_training_cases_share_response_graph_and_loss_interfaces',
               'healthy_targets_do_not_affect_model_inputs', 'full_199_frame_forward_backward_and_weight_roundtrip',
               'independent_model_kernels_and_all_frame_boundary_contraction']
    assert not list(old_root.rglob('*0143*'))
    assert data.sha(root/'preparation.json') == record_hash
    assert all(data.sha(p) == digest for p, digest in sources.items())
    result = {'schema': 'hemo-healthy-coronary-case-audit-v1', 'passed': True, 'checks': checks,
              'source_sha256': sources, 'preparation_sha256': record_hash,
              'strata': plan['strata'], 'maximum_gradient_error': gradient_maximum,
              'old_new_overlap_nodes': len(overlap), 'quotient_directed_edges': len(expected_edges),
              'minimum_region_sample': int(actual_quota.min()), 'maximum_region_sample': int(actual_quota.max()),
              'training_interface_cases': smoke, 'smoke_model_hidden': 8, 'smoke_model_processors': 1,
              'smoke_model_trained': False, 'smoke_loss': float(loss.detach()), 'independent_model_stages': stages,
              'maximum_contraction_error': float(np.max(np.abs(predicted.detach().numpy()-independent))),
              'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
              'regions_anatomically_verified': False, 'physical_units_verified': False,
              'model_accuracy_accepted': False, 'scientific_acceptance': False, 'full_system_complete': False,
              'wall_seconds': time.monotonic()-start,
              'output_sha256': {str(p.relative_to(out)): data.sha(p) for p in sorted(out.rglob('*')) if p.is_file()}}
    save(out/'checks.json', result)
    print(json.dumps({'passed': True, 'checks': len(checks), 'cases': len(smoke), 'wall_seconds': result['wall_seconds']}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); audit(args.root, args.output)
