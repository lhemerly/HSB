#!/usr/bin/env python3
"""Check isolated response equations, frozen training selection and field errors."""
import argparse
import copy
from pathlib import Path
import time

import numpy as np
import torch
import torch.nn.functional as functional

import coronary_response_operator as response
import diagnose_coronary_representation as diagnostic
import train_coronary_boundary as pipeline
import train_coronary_response as training
from meshgraphnet_reference import evaluate, matrix, tensor, SCHEMA
from prepare_coronary_reference import sha
from validate_coronary_representation import compare_metrics


def fixture():
    rng = np.random.default_rng(42); n = 5; ports = 3
    edges = np.array([[i, (i+1) % n] for i in range(n)] + [[(i+1) % n, i] for i in range(n)])
    normal = np.array([[0., 0., -1.], [1., 0., 0.], [0., 1., 0.]])
    g = {'port_centroids_source': rng.normal(size=(ports, 3)), 'port_normals': normal,
         'wall_distance_source': rng.uniform(.01, .5, n), 'port_distance_source': rng.uniform(.5, 2, (n, ports)),
         'source_step_interval': .04, 'mesh_edges': edges}
    pressure = rng.normal(size=(8, 2))*20+10000
    case = {'positions': rng.normal(size=(n, 3))*.01, 'geometry': g, 'area': np.array([2., 1., 1.])*1e-5,
            'inlet': 0, 'outlets': np.array([1, 2]), 'directions': rng.normal(size=(n, 6)),
            'port_directions': rng.normal(size=(n, ports, 3)), 'frames': list(range(2, 8)),
            'speed': rng.normal(size=8)*.2, 'outlet_pressure': pressure,
            'p_ref': pressure.mean(axis=1)}
    norm = {'position_scale': .04, 'velocity_scale': .2, 'pressure_scale': 200.,
            'source_dt_scale': .04, 'pressure_gauge_mode': 'time_dependent_offset_invariant'}
    return case, norm


def explicit_contraction(a, b, flow, pressure):
    # Separate f64 implementation, summing one condition channel at a time.
    result = np.zeros((len(flow), len(a), 4))
    for k in range(6):
        result += flow[:, None, k, None].astype(float)*a[None, :, k, :].astype(float)
    for j in range(b.shape[1]):
        for lag in range(3):
            result += pressure[:, None, j, lag, None].astype(float)*b[None, :, j, lag, :].astype(float)
    return result


def mlp(record, value):
    assert record['normalization'] is None
    for i, layer in enumerate(record['layers']):
        # nn.Linear stores contiguous [output,input] weights. A transposed
        # serialized view can select a different CPU GEMM reduction order.
        value = functional.linear(value, tensor(layer['weight']).T.contiguous(), torch.tensor(layer['bias']))
        if i+1 < len(record['layers']):
            value = value.clamp_min(0)
    return value


def reference_kernels(record, graph):
    graph_record = {'schema': SCHEMA, 'nodes': matrix(graph['nodes']), 'edge_sets': [{
        'name': 'mesh_and_boundary', 'edges': graph['edges'].tolist(), 'features': matrix(graph['attributes'])}]}
    stages = []
    evaluate(record['geometry'], graph_record, lambda stage, value: stages.append(value.detach().clone()))
    latent = stages[-1]; n = graph['n']; selected = graph['port_edge_index']; pair = graph['index'][selected]
    with torch.inference_mode():
        a = mlp(record['flow_decoder'], latent[:n]).reshape(n, 6, 4)
        value = torch.cat([latent[pair[:, 1]], latent[pair[:, 0]], graph['attributes'][selected]], dim=1)
        b = mlp(record['pressure_decoder'], value).reshape(n, graph['outlet_slots'], 3, 4)
    return a, b, len(stages)


def analytic_checks():
    torch.manual_seed(45); case, norm = fixture(); graph = response.prepare_graph(case, norm)
    model = response.ResponseModel(8, 2).eval(); conditions = response.conditions(case, norm)
    with torch.inference_mode():
        kernels = model.kernels(graph); direct = model(graph, *conditions)
        expected = explicit_contraction(*(x.numpy() for x in kernels), *(x.numpy() for x in conditions))
        np.testing.assert_allclose(direct.numpy(), expected, rtol=3e-5, atol=2e-5)
        np.testing.assert_array_equal(response.contract(*kernels, torch.zeros_like(conditions[0]),
                                                       torch.zeros_like(conditions[1])).numpy(), np.zeros(direct.shape))
        # Cached kernels and a fresh full graph call have identical outputs.
        np.testing.assert_array_equal(direct, response.contract(*kernels, *conditions))
        restored = response.load_model(model.export())
        np.testing.assert_array_equal(direct, restored(graph, *conditions))
        a, b, stages = reference_kernels(model.export(), graph)
        np.testing.assert_array_equal(a, kernels[0]); np.testing.assert_array_equal(b, kernels[1])
    checks = 6
    changed = copy.deepcopy(case)
    changed['truth'] = np.full((8, 5, 4), 1e20); changed['regions'] = ['not an input']; changed['case'] = 'ignored'
    changed['speed'] *= 7; changed['outlet_pressure'] *= 2; changed['p_ref'] *= 2
    other = response.prepare_graph(changed, norm)
    for key in ('nodes', 'attributes', 'index', 'port_edge_index'):
        np.testing.assert_array_equal(graph[key], other[key]); checks += 1
    # A separate offset at every history timestamp cancels before f32 features.
    changed = copy.deepcopy(case); offset = np.arange(8)*213.5
    changed['outlet_pressure'] += offset[:, None]; changed['p_ref'] += offset
    for a, b in zip(conditions, response.conditions(changed, norm), strict=True):
        np.testing.assert_array_equal(a, b); checks += 1
    # Permuting outlet slots and their pressure kernels preserves the contraction.
    with torch.inference_mode():
        swapped = response.contract(kernels[0], kernels[1][:, [1, 0]], conditions[0], conditions[1][:, [1, 0]])
        np.testing.assert_allclose(swapped, direct, rtol=3e-5, atol=2e-5); checks += 1
        model.zero_response()
        np.testing.assert_array_equal(model(graph, *conditions), np.zeros(direct.shape)); checks += 1
    # Reverse-mode gradients for both kernel families and both condition inputs.
    rng = np.random.default_rng(91)
    values = [torch.tensor(rng.normal(size=s), dtype=torch.float64, requires_grad=True)
              for s in [(2, 6, 4), (2, 2, 3, 4), (3, 6), (3, 2, 3)]]
    assert torch.autograd.gradcheck(response.contract, tuple(values), eps=1e-6, atol=1e-5, rtol=1e-4); checks += 1
    for key, replacement in [('schema', 'unknown'), ('flow_basis', 'ordinal_time'), ('history_samples', 4)]:
        record = model.export(); record[key] = replacement
        try:
            response.load_model(record)
        except AssertionError:
            checks += 1
        else:
            raise AssertionError('unknown response contract admitted')
    return {'checks': checks, 'gradient_check_input_elements': sum(x.numel() for x in values),
            'serialized_geometry_stages': stages}


def audit(root, output):
    contract = diagnostic.read(root/'contract.json'); selected = diagnostic.read(root/'selection.json')
    completion = diagnostic.read(root/'completion.json'); norm = diagnostic.read(root/'normalization.json')
    history = diagnostic.read(root/'progress.json'); record = diagnostic.read(root/'model.json')
    assert selected['contract_sha256'] == sha(root/'contract.json')
    assert selected['normalization_sha256'] == sha(root/'normalization.json')
    assert selected['model_sha256'] == sha(root/'model.json')
    for path, expected in contract['source_sha256'].items():
        assert expected == sha(root/'sources'/Path(path).name)
        # This auditor is recorded but never imported/executed by training.
        # Preserve its original snapshot while allowing independently versioned
        # audit fixes; every training runtime source must still match exactly.
        if Path(path).resolve() != Path(__file__).resolve():
            assert sha(path) == expected
    config, manifest, source = training.setup(Path(contract['source_fit']))
    assert sha(Path(contract['source_fit'])/'training-config.json') == contract['source_config_sha256']
    assert contract['native_admission_sha256'] == sha(source/'native/validation.json')
    items = [x for x in manifest['cases'] if x['split'] == 'train']
    assert [x['case'] for x in items] == contract['cases']
    cases = [training.load_case(item, source, config) for item in items]
    assert pipeline.normalizer(cases) == norm
    weights = training.attach_training(cases, config, norm)
    with np.load(root/'loss-weights.npz', allow_pickle=False) as stored:
        for name, w in weights.items():
            np.testing.assert_array_equal(w, stored[name])
    assert [r['step'] for r in history] == [0]+[i for i in range(1, contract['steps']+1)
        if i % contract['report_every'] == 0 or i == contract['steps']]
    assert selected['selected_step'] == min(history, key=lambda r: r['training_score'])['step']
    chosen = next(r for r in history if r['step'] == selected['selected_step'])
    assert selected['training_score'] == chosen['training_score']
    rng = np.random.default_rng(contract['seed']); schedule = []
    while len(schedule) < contract['steps']:
        schedule.extend(rng.permutation(len(cases)).tolist())
    assert schedule[:contract['steps']] == completion['case_schedule']
    model = response.load_model(record); reports = []
    for row in history:
        path = root/f"prediction-{row['step']:04}.npz"
        assert sha(path) == row['predictions_sha256']
        predictions = np.load(path, allow_pickle=False); losses = []; all_gates = []
        for case, metrics in zip(cases, row['cases'], strict=True):
            assert case['case'] == metrics['case']
            pred = predictions[case['case']]; truth = case['truth'][case['frames']]
            reference = case['p_ref'][case['frames']]; baseline = case['p_base'][case['frames']]
            compare_metrics(pred, truth, baseline, reference, case['weights'], norm, metrics['metrics']['global'])
            for region in case['regions']:
                compare_metrics(pred, truth, baseline, reference, region['weights'], norm, metrics['metrics']['regions'][region['name']])
            error = (pred-truth)/np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
            loss = float(np.sum(error**2*weights[case['case']][None])/(len(pred)*4))
            np.testing.assert_allclose(loss, metrics['loss'], rtol=2e-14); losses.append(loss)
            checks = [m['velocity_relative_l2'] < .2 and m['pressure_difference_relative_l2'] < .3
                      for m in [metrics['metrics']['global'], *metrics['metrics']['regions'].values()]]
            assert metrics['gates']['global'] == checks[0]
            assert list(metrics['gates']['regions'].values()) == checks[1:]
            assert metrics['training_gate_passed'] == all(checks); all_gates.append(all(checks))
        np.testing.assert_allclose(row['training_score'], np.mean(losses), rtol=2e-14)
        assert row['training_gate_passed'] == all(all_gates)
    assert chosen['training_gate_passed'] == selected['training_gate_passed']
    for case in cases:
        graph = case['response_graph']; condition = response.conditions(case, norm)
        with torch.inference_mode():
            kernels = model.kernels(graph); raw = response.contract(*kernels, *condition).numpy()
        prediction = response.physical(raw, case, norm)
        with np.load(root/f"prediction-{chosen['step']:04}.npz") as stored:
            np.testing.assert_array_equal(prediction, stored[case['case']])
        a, b, stages = reference_kernels(record, graph)
        np.testing.assert_array_equal(a, kernels[0]); np.testing.assert_array_equal(b, kernels[1])
        independent = explicit_contraction(a.numpy(), b.numpy(), *(x.numpy() for x in condition))
        np.testing.assert_allclose(raw, independent, rtol=3e-5, atol=2e-5)
        start = time.monotonic()
        with torch.inference_mode():
            for _ in range(10):
                repeated = response.contract(*kernels, *condition)
        seconds = time.monotonic()-start
        np.testing.assert_array_equal(repeated, raw)
        np.savez_compressed(output/(case['case']+'-kernels.npz'), flow=a.numpy(), pressure=b.numpy())
        reports.append({'case': case['case'], 'global': next(c['metrics']['global'] for c in chosen['cases'] if c['case'] == case['case']),
                        'independent_geometry_stages': stages, 'kernels_exact': True, 'replay_exact': True,
                        'contraction_f64_max_absolute_error': float(np.max(np.abs(raw-independent))),
                        'cached_cpu_all_frames_mean_seconds_10_repeats': seconds/10})
    opened = chosen['training_gate_passed'] and chosen['step'] > 0
    assert completion['validation_assets_loaded'] == opened and not selected['validation_assets_loaded']
    validation = None
    if opened:
        assert selected['created_unix_ns'] < completion['finished_unix_ns']
        case = training.load_case(next(x for x in manifest['cases'] if x['split'] == 'validation'), source, config)
        pipeline.regional.attach(cases+[case], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        case['response_graph'] = response.prepare_graph(case, norm)
        pred = response.predict(model, case, norm); baseline, _ = pipeline.baselines(case, cases, norm)
        validation = pipeline.assess(pred, case, norm, baseline)
        assert validation == diagnostic.read(root/'validation.json')
        with np.load(root/'validation-predictions.npz', allow_pickle=False) as saved:
            np.testing.assert_array_equal(pred, saved['prediction'])
            for name, value in baseline.items():
                np.testing.assert_array_equal(value, saved[name])
        assert completion['validation_gate_passed'] == validation['conditional_reconstruction_gate_passed']
    else:
        assert not list(root.glob('validation*')) and not completion['validation_gate_passed']
    assert not completion['evaluation_assets_loaded'] and not list(source.rglob('*0143*'))
    return {'selected_step': chosen['step'], 'training_gate_passed': chosen['training_gate_passed'],
            'training_pinned_auditor_sha256': contract['source_sha256']['scripts/validate_coronary_response.py'],
            'current_auditor_sha256': sha(__file__),
            'cases': reports, 'training_metrics_checked': len(history)*len(cases),
            'validation_assets_loaded': opened, 'validation': validation, 'evaluation_assets_loaded': False,
            'scientific_acceptance': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=False)
    start = time.monotonic(); torch.set_num_threads(4); torch.use_deterministic_algorithms(True)
    record = {'analytic': analytic_checks(), 'script_sha256': sha(__file__)}
    if args.root is not None:
        record['audit'] = audit(args.root, args.output)
    record.update(passed=True, wall_seconds=time.monotonic()-start)
    diagnostic.save(args.output/'checks.json', record)
    print({'passed': True, 'analytic': record['analytic'], 'wall_seconds': record['wall_seconds']}, flush=True)


if __name__ == '__main__':
    main()
