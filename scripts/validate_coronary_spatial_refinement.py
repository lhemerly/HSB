#!/usr/bin/env python3
"""Independent gradient, provenance, field and frozen-base refinement checks."""
import argparse
from pathlib import Path
import time

import numpy as np
import torch

import coronary_response_operator as response
import coronary_spatial_response as spatial
import diagnose_coronary_representation as io
import refine_coronary_spatial as training
import train_coronary_boundary as pipeline
import train_coronary_response as base
import validate_coronary_response as operator
import validate_coronary_spatial as independent
from prepare_coronary_reference import sha
from validate_coronary_finetune import independent_weights
from validate_coronary_representation import compare_metrics


def optimizer_checks():
    checks = 0; derivatives = 0; errors = []
    for mode in spatial.MODES:
        torch.manual_seed(913)
        case, norm = operator.fixture()
        graph = response.prepare_graph(case, norm)
        model = spatial.SpatialResponse(response.ResponseModel(8, 2).export(), mode, 16).eval()
        context = model.context(graph)
        context = {k: v.double() if isinstance(v, torch.Tensor) else v for k, v in context.items()}
        model.double()
        condition = [x.double() for x in response.conditions(case, norm)]
        cases = []; contexts = {}
        for name, frames, factor in [('short', 2, .7), ('long', 5, 1.3)]:
            conditions = [x[:frames]*factor for x in condition]
            with torch.no_grad():
                pred = model(context, *conditions)
                target = pred+.04*torch.cos(torch.arange(pred.numel(), dtype=torch.float64).reshape(pred.shape))
            weight = torch.rand((5, 4), dtype=torch.float64)+.1
            weight = weight/weight.sum(dim=0)*factor
            cases.append({'case': name, 'response_conditions': conditions, 'target': target, 'loss_weight': weight})
            contexts[name] = context
        def reference_loss():
            values = []
            with torch.no_grad():
                for item in cases:
                    error = model(contexts[item['case']], *item['response_conditions']).numpy()-item['target'].numpy()
                    values.append(np.sum(error**2*item['loss_weight'].numpy()[None])/(4*len(error)))
            return float(np.mean(values))
        initial = reference_loss()
        model.zero_grad(set_to_none=True)
        value = training.objective_backward(model, contexts, cases)
        np.testing.assert_allclose(value, initial, rtol=1e-13, atol=1e-14); checks += 1
        # Numerical derivatives use a separate NumPy loss and unequal frame counts.
        parameters = [model.flow_decoder.layers[0].weight, model.flow_decoder.layers[-1].weight,
                      model.pressure_decoder.layers[-1].bias]
        for parameter in parameters:
            indices = np.linspace(0, parameter.numel()-1, 4, dtype=int)
            for index in indices:
                gradient = float(parameter.grad.reshape(-1)[index])
                before = float(parameter.detach().reshape(-1)[index]); epsilon = 1e-6
                with torch.no_grad(): parameter.reshape(-1)[index] = before+epsilon
                plus = reference_loss()
                with torch.no_grad(): parameter.reshape(-1)[index] = before-epsilon
                minus = reference_loss()
                with torch.no_grad(): parameter.reshape(-1)[index] = before
                numerical = (plus-minus)/(2*epsilon)
                np.testing.assert_allclose(gradient, numerical, rtol=3e-5, atol=1e-10)
                errors.append(abs(gradient-numerical)); derivatives += 1
        checks += 1
        frozen = {k: v.detach().clone() for k, v in model.base.state_dict().items()}
        assert all(p.grad is None for p in model.base.parameters()); checks += 1
        parameters = [p for p in model.parameters() if p.requires_grad]
        optimizer = torch.optim.LBFGS(parameters, **training.SETTINGS)
        def closure():
            optimizer.zero_grad(set_to_none=True)
            return training.objective_backward(model, contexts, cases)
        optimizer.step(closure)
        assert reference_loss() <= initial; checks += 1
        assert all(torch.equal(v, model.base.state_dict()[k]) for k, v in frozen.items()); checks += 1
        assert all(torch.isfinite(p).all() for p in parameters); checks += 1
    return {'optimizer_checks': checks, 'finite_difference_parameter_scalars': derivatives,
            'gradient_max_absolute_error': max(errors)}


def audit(root):
    contract = io.read(root/'contract.json'); selection = io.read(root/'selection.json')
    done = io.read(root/'completion.json')
    assert contract['arms'] == spatial.MODES and contract['optimizer_settings'] == training.SETTINGS
    for name in ['contract', 'normalization', 'model']:
        assert sha(root/(name+'.json')) == selection[name+'_sha256']
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(root/'sources'/Path(path).name)
    initial, binding, config, manifest, source, cases, norm, originals = training.prepare()
    assert binding == contract['initial_sha256'] and norm == io.read(root/'normalization.json')
    graphs = {c['case']: c['response_graph'] for c in cases}
    cached = io.read(training.INITIAL/'contexts.json')
    weights = {c['case']: independent_weights(c, norm, .1) for c in cases}
    results = {}; count = 0
    steps = [0]+[x for x in range(1, contract['steps_per_arm']+1)
                 if x % contract['report_every'] == 0 or x == contract['steps_per_arm']]
    for mode in spatial.MODES:
        directory = root/mode; endpoint = selection['endpoints'][mode]
        for name in ['model', 'initial-model']:
            key = name.replace('-', '_')+'_sha256'
            assert sha(directory/(name+'.json')) == endpoint[key]
        initial_record = io.read(directory/'initial-model.json')
        assert initial_record == originals[mode].export()
        record = io.read(directory/'model.json')
        for key in initial_record.keys()-{'flow_decoder', 'pressure_decoder'}:
            assert record[key] == initial_record[key]
        model = spatial.load_model(record); contexts = {}; stage_counts = {}
        for case, item in zip(cases, cached[mode], strict=True):
            assert case['case'] == item['case']
            path = training.INITIAL/mode/'contexts'/(case['case']+'.npz')
            assert sha(path) == item['sha256']
            context = model.context(graphs[case['case']]); contexts[case['case']] = context
            assert context['base_fingerprint'] == item['base_fingerprint']
            expected, stages = independent.reference_context(record, graphs[case['case']])
            stage_counts[case['case']] = stages
            with np.load(path) as saved:
                for key, value in expected.items():
                    np.testing.assert_array_equal(saved[key], context[key])
                    np.testing.assert_allclose(saved[key], value, rtol=2e-7, atol=2e-7)
            np.testing.assert_allclose(case['loss_weight'], weights[case['case']], rtol=2e-7, atol=1e-12)
        history = io.read(directory/'progress.json')
        assert [r['step'] for r in history] == steps and endpoint['report'] == history[-1]
        prior_calls = 0; prior_iterations = 0
        for row in history:
            path = directory/f"prediction-{row['step']:04}.npz"
            assert sha(path) == row['predictions_sha256']
            if row['step']:
                assert row['closure_calls'] == row['optimizer_evaluations'] >= row['step']
                assert row['closure_calls'] >= prior_calls and prior_iterations <= row['optimizer_iterations'] <= row['step']
                prior_calls = row['closure_calls']; prior_iterations = row['optimizer_iterations']
            losses = []; values = []
            with np.load(path) as predictions:
                for case, metric in zip(cases, row['cases'], strict=True):
                    assert metric['case'] == case['case']
                    pred = predictions[case['case']]; truth = case['truth'][case['frames']]
                    pref = case['p_ref'][case['frames']]; pbase = case['p_base'][case['frames']]
                    compare_metrics(pred, truth, pbase, pref, case['weights'], norm, metric['metrics']['global'])
                    for region in case['regions']:
                        compare_metrics(pred, truth, pbase, pref, region['weights'], norm, metric['metrics']['regions'][region['name']])
                    error = (pred-truth)/np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
                    loss = np.sum(error**2*weights[case['case']][None])/(4*len(error))
                    np.testing.assert_allclose(loss, metric['loss'], rtol=3e-7, atol=1e-12)
                    losses.append(loss)
                    metrics = [metric['metrics']['global'], *metric['metrics']['regions'].values()]
                    values.extend(metrics)
                    assert metric['training_gate_passed'] == all(m['velocity_relative_l2'] < .2 and m['pressure_difference_relative_l2'] < .3 for m in metrics)
                    if row['step'] == 0:
                        previous_step = initial['endpoints'][mode]['report']['step']
                        with np.load(training.INITIAL/mode/f'prediction-{previous_step:04}.npz') as previous:
                            np.testing.assert_array_equal(pred, previous[case['case']])
                        case['response_graph'] = contexts[case['case']]
                        np.testing.assert_array_equal(response.predict(originals[mode], case, norm), pred)
                    count += 1
            np.testing.assert_allclose(row['training_score'], np.mean(losses), rtol=3e-7, atol=1e-12)
            v = max(m['velocity_relative_l2'] for m in values); p = max(m['pressure_difference_relative_l2'] for m in values)
            assert row['absolute_gate'] == {'maximum_velocity_relative_l2': v, 'maximum_pressure_difference_relative_l2': p,
                                            'maximum_threshold_ratio': max(v/.2, p/.3), 'passed': v < .2 and p < .3}
            assert row['training_gate_passed'] == row['absolute_gate']['passed']
        assert done['closure_calls'][mode] == prior_calls
        changed = {}
        for name, value in model.state_dict().items():
            before = originals[mode].state_dict()[name]
            changed[name] = int(torch.count_nonzero(value != before))
            if name.startswith('base.'): assert changed[name] == 0
        parity = []
        with np.load(directory/f"prediction-{contract['steps_per_arm']:04}.npz") as saved:
            for case in cases:
                case['response_graph'] = contexts[case['case']]
                np.testing.assert_array_equal(response.predict(model, case, norm), saved[case['case']])
                a, b = independent.reference_kernels(record, contexts[case['case']])
                with torch.inference_mode():
                    kernels = model.kernels(contexts[case['case']])
                    raw = model(contexts[case['case']], *case['response_conditions']).numpy()
                np.testing.assert_array_equal(a, kernels[0]); np.testing.assert_array_equal(b, kernels[1])
                expected = operator.explicit_contraction(a.numpy(), b.numpy(), *(x.numpy() for x in case['response_conditions']))
                np.testing.assert_allclose(raw, expected, rtol=3e-5, atol=2e-5)
                parity.append({'case': case['case'], 'base_geometry_stages': stage_counts[case['case']],
                               'replay_exact': True, 'kernels_exact': True,
                               'contraction_f64_max_absolute_error': float(np.max(np.abs(raw-expected)))})
        results[mode] = {'absolute_gate': history[-1]['absolute_gate'], 'training_score': history[-1]['training_score'],
                         'final_cases': history[-1]['cases'], 'parity': parity, 'closure_calls': prior_calls,
                         'optimizer_iterations': prior_iterations, 'changed_parameter_scalars': changed}
    passing = [m for m, result in results.items() if result['absolute_gate']['passed']]
    chosen = min(passing or spatial.MODES, key=lambda m: (results[m]['training_score'], m))
    assert selection['selected'] == done['selected'] == chosen
    assert selection['selected_step'] == done['selected_step'] == contract['steps_per_arm']
    assert sha(root/'model.json') == sha(root/chosen/'model.json')
    validation = None
    if results[chosen]['absolute_gate']['passed']:
        assert selection['created_unix_ns'] < done['finished_unix_ns']
        model = spatial.load_model(io.read(root/'model.json'))
        case = base.load_case(next(x for x in manifest['cases'] if x['split'] == 'validation'), source, config)
        pipeline.regional.attach(cases+[case], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        case['response_graph'] = model.context(response.prepare_graph(case, norm))
        pred = response.predict(model, case, norm); baselines, _ = pipeline.baselines(case, cases, norm)
        validation = pipeline.assess(pred, case, norm, baselines)
        assert validation == io.read(root/'validation.json')
        with np.load(root/'validation-predictions.npz') as saved:
            np.testing.assert_array_equal(pred, saved['prediction'])
            for name, value in baselines.items(): np.testing.assert_array_equal(value, saved[name])
        assert done['validation_gate_passed'] == validation['conditional_reconstruction_gate_passed']
    else:
        assert not list(root.glob('validation*')) and not done['validation_gate_passed']
    assert done['validation_assets_loaded'] == (validation is not None)
    assert not done['evaluation_assets_loaded'] and not list(source.rglob('*0143*'))
    assert all(sha(p) == h for p, h in contract['sources_sha256'].items())
    return {'selected': chosen, 'reported_case_trajectories_checked': count, 'arms': results,
            'validation_assets_loaded': validation is not None, 'validation': validation,
            'evaluation_assets_loaded': False, 'scientific_acceptance': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(4); torch.use_deterministic_algorithms(True)
    started = time.monotonic()
    result = {'optimizer': optimizer_checks(), 'spatial': independent.analytic(), 'script_sha256': sha(__file__)}
    if args.root: result['audit'] = audit(args.root)
    result.update(passed=True, wall_seconds=time.monotonic()-started)
    io.save(args.output/'checks.json', result)
    print({'passed': True, 'optimizer': result['optimizer'], 'spatial': result['spatial'],
           'wall_seconds': result['wall_seconds']}, flush=True)


if __name__ == '__main__':
    main()
