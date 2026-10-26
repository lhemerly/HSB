#!/usr/bin/env python3
"""Independent training-weight, matched-endpoint, metric and coefficient audits."""
import argparse
import copy
from pathlib import Path
import time

import numpy as np
import torch

import coronary_regional_weights as weights
import coronary_region_objective as original
import coronary_response_operator as response
import diagnose_coronary_representation as io
import finetune_coronary_regions as finetune
import train_coronary_boundary as pipeline
import train_coronary_response as base
import validate_coronary_response as operator_audit
from prepare_coronary_reference import sha
from validate_coronary_representation import compare_metrics


def independent_weights(case, norm, floor):
    truth = case['truth'][case['frames']]
    result = np.tile(case['weights'][:, None]/2, (1, 4))
    scale = np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
    for region in case['regions']:
        w = region['weights']
        v = np.sqrt(np.sum(truth[:, :, :3]**2*w[None, :, None])/(len(truth)*3))
        p = np.sqrt(np.sum((truth[:, :, 3]-case['p_ref'][case['frames'], None])**2*w[None])/len(truth))
        denominator = np.maximum(np.array([v, v, v, p]), floor*scale)
        result += w[:, None]/(2*len(case['regions']))*(scale/denominator)**2
    return result.astype(np.float32)


def analytic_checks():
    rng = np.random.default_rng(45)
    truth = rng.normal(size=(4, 3, 4))
    truth[:, :, :3] *= np.array([.3, .003, 0.])[None, :, None]
    case = {'split': 'train', 'frames': list(range(4)), 'truth': truth, 'p_ref': np.zeros(4),
            'case': 'analytic', 'weights': np.array([.2, .3, .5]),
            'regions': [{'name': str(i), 'weights': np.eye(3)[i], 'selection_sha256': 'analytic'} for i in range(3)]}
    norm = {'velocity_scale': .2, 'pressure_scale': 2.}
    baseline, _ = original.training_weights(case, norm)
    expected, _ = weights.fit(case, norm, .1)
    np.testing.assert_array_equal(baseline, expected)
    count = 1
    for floor in [.1, .01, .001]:
        actual, statistics = weights.fit(case, norm, floor)
        np.testing.assert_allclose(actual, independent_weights(case, norm, floor), rtol=2e-7, atol=1e-12)
        assert statistics['scale_floor_fraction'] == floor and np.isfinite(actual).all()
        assert np.all(actual >= baseline)
        changed = copy.deepcopy(case); offsets = np.array([0., 1., -2., 3.])
        changed['truth'][:, :, 3] += offsets[:, None]; changed['p_ref'] += offsets
        shifted, _ = weights.fit(changed, norm, floor)
        np.testing.assert_array_equal(actual, shifted)
        pred = torch.tensor(rng.normal(size=truth.shape), requires_grad=True)
        loss = (pred.square()*torch.tensor(actual)[None]).sum()/(4*len(truth)); loss.backward()
        np.testing.assert_allclose(pred.grad, 2*pred.detach().numpy()*actual[None]/(4*len(truth)), rtol=1e-14, atol=1e-14)
        count += 4
    for floor in [0., -.1, .1001, float('inf'), float('nan')]:
        try: weights.fit(case, norm, floor)
        except AssertionError: count += 1
        else: raise AssertionError('invalid floor admitted')
    for split in ['validation', 'evaluation_reserved']:
        try: weights.fit(case | {'split': split}, norm, .01)
        except AssertionError: count += 1
        else: raise AssertionError('non-training labels admitted')
    for v, p, passed in [(.19, .29, True), (.2, .1, False), (.1, .3, False), (.21, .01, False)]:
        rows = [{'metrics': {'global': {'velocity_relative_l2': .1, 'pressure_difference_relative_l2': .1},
                'regions': {'small': {'velocity_relative_l2': v, 'pressure_difference_relative_l2': p}}}}]
        assert weights.absolute_gate(rows)['passed'] == passed
        count += 1
    return {'weight_and_gate_checks': count, 'operator': operator_audit.analytic_checks()}


def audit(root, output):
    contract = io.read(root/'contract.json'); selected = io.read(root/'selection.json'); done = io.read(root/'completion.json')
    assert sha(root/'contract.json') == selected['contract_sha256']
    assert sha(root/'normalization.json') == selected['normalization_sha256']
    assert contract['arms'] == finetune.ARMS
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(root/'sources'/Path(path).name)
    initial = Path(contract['initial'])
    prior, initial_selection, binding, config, manifest, source, cases, norm = finetune.prepare(initial)
    assert binding == contract['initial_sha256'] and norm == io.read(root/'normalization.json')
    rng = np.random.default_rng(contract['seed']); schedule = []
    while len(schedule) < contract['steps_per_arm']:
        schedule.extend(rng.permutation(len(cases)).tolist())
    assert selected['case_schedule'] == schedule[:contract['steps_per_arm']]
    steps = [0]+[i for i in range(1, contract['steps_per_arm']+1) if i % contract['report_every'] == 0 or i == contract['steps_per_arm']]
    results = {}; models = {}; gates = {}; comparisons = 0
    for name, floor in contract['arms'].items():
        directory = root/name; history = io.read(directory/'progress.json')
        assert [r['step'] for r in history] == steps
        weights_file = np.load(directory/'loss-weights.npz', allow_pickle=False)
        fitted = io.read(directory/'weight-fit.json'); expected_weights = {}
        for case, row in zip(cases, fitted, strict=True):
            actual, statistics = weights.fit(case, norm, floor)
            assert row == statistics
            independent = independent_weights(case, norm, floor)
            np.testing.assert_allclose(actual, independent, rtol=2e-7, atol=1e-12)
            np.testing.assert_array_equal(actual, weights_file[case['case']])
            if name == 'control':
                np.testing.assert_array_equal(actual, np.load(initial/'loss-weights.npz')[case['case']])
            expected_weights[case['case']] = independent
        for row in history:
            path = directory/f"prediction-{row['step']:04}.npz"
            assert sha(path) == row['predictions_sha256']
            predictions = np.load(path, allow_pickle=False); losses = []; gate_values = []
            for case, metrics in zip(cases, row['cases'], strict=True):
                assert case['case'] == metrics['case']
                pred = predictions[case['case']]; truth = case['truth'][case['frames']]
                pref = case['p_ref'][case['frames']]; pbase = case['p_base'][case['frames']]
                compare_metrics(pred, truth, pbase, pref, case['weights'], norm, metrics['metrics']['global'])
                for region in case['regions']:
                    compare_metrics(pred, truth, pbase, pref, region['weights'], norm, metrics['metrics']['regions'][region['name']])
                e = (pred-truth)/np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
                loss = np.sum(e**2*expected_weights[case['case']][None])/(4*len(e))
                np.testing.assert_allclose(loss, metrics['loss'], rtol=3e-7, atol=1e-12); losses.append(loss)
                values = [metrics['metrics']['global'], *metrics['metrics']['regions'].values()]
                gate = all(m['velocity_relative_l2'] < .2 and m['pressure_difference_relative_l2'] < .3 for m in values)
                assert metrics['training_gate_passed'] == gate
                gate_values.extend(values); comparisons += 1
                if row['step'] == 0:
                    np.testing.assert_array_equal(pred, np.load(initial/f"prediction-{initial_selection['selected_step']:04}.npz")[case['case']])
            np.testing.assert_allclose(row['training_score'], np.mean(losses), rtol=3e-7, atol=1e-12)
            vmax = max(m['velocity_relative_l2'] for m in gate_values)
            pmax = max(m['pressure_difference_relative_l2'] for m in gate_values)
            expected_gate = {'maximum_velocity_relative_l2': vmax, 'maximum_pressure_difference_relative_l2': pmax,
                             'maximum_threshold_ratio': max(vmax/.2, pmax/.3), 'passed': vmax < .2 and pmax < .3}
            assert row['absolute_gate'] == expected_gate and row['training_gate_passed'] == expected_gate['passed']
        endpoint = selected['endpoints'][name]
        assert endpoint['step'] == contract['steps_per_arm'] and endpoint['report'] == history[-1]
        assert endpoint['absolute_gate'] == history[-1]['absolute_gate']
        assert sha(directory/'model.json') == endpoint['model_sha256']
        record = io.read(directory/'model.json'); models[name] = response.load_model(record)
        gates[name] = endpoint['absolute_gate']; details = []
        for case in cases:
            graph = case['response_graph']; condition = response.conditions(case, norm)
            with torch.inference_mode():
                kernel = models[name].kernels(graph); raw = response.contract(*kernel, *condition).numpy()
            prediction = response.physical(raw, case, norm)
            np.testing.assert_array_equal(prediction, np.load(directory/f"prediction-{endpoint['step']:04}.npz")[case['case']])
            a, b, stages = operator_audit.reference_kernels(record, graph)
            np.testing.assert_array_equal(a, kernel[0]); np.testing.assert_array_equal(b, kernel[1])
            independent = operator_audit.explicit_contraction(a.numpy(), b.numpy(), *(x.numpy() for x in condition))
            np.testing.assert_allclose(raw, independent, rtol=3e-5, atol=2e-5)
            details.append({'case': case['case'], 'replay_exact': True, 'kernels_exact': True,
                'independent_geometry_stages': stages, 'contraction_f64_max_absolute_error': float(np.max(np.abs(raw-independent)))})
        results[name] = {'floor': floor, 'absolute_gate': gates[name], 'final_cases': history[-1]['cases'], 'parity': details}
    passing = [name for name, gate in gates.items() if gate['passed']]
    chosen = min(passing, key=lambda name: (gates[name]['maximum_threshold_ratio'], name)) if passing else None
    assert selected['selected_arm'] == done['selected_arm'] == chosen
    assert not selected['validation_assets_loaded'] and done['validation_assets_loaded'] == (chosen is not None)
    validation = None
    if chosen is not None:
        assert selected['created_unix_ns'] < done['finished_unix_ns']
        case = base.load_case(next(x for x in manifest['cases'] if x['split'] == 'validation'), source, config)
        pipeline.regional.attach(cases+[case], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        case['response_graph'] = response.prepare_graph(case, norm)
        pred = response.predict(models[chosen], case, norm); baseline, _ = pipeline.baselines(case, cases, norm)
        validation = pipeline.assess(pred, case, norm, baseline)
        assert validation == io.read(root/'validation.json')
        saved = np.load(root/'validation-predictions.npz', allow_pickle=False)
        np.testing.assert_array_equal(pred, saved['prediction'])
        for name, value in baseline.items(): np.testing.assert_array_equal(value, saved[name])
        assert done['validation_gate_passed'] == validation['conditional_reconstruction_gate_passed']
    else:
        assert not list(root.glob('validation*')) and not done['validation_gate_passed']
    assert not done['evaluation_assets_loaded'] and not list(source.rglob('*0143*'))
    assert all(sha(p) == h for p,h in contract['sources_sha256'].items())
    return {'arms': results, 'selected_arm': chosen, 'reported_case_trajectories_checked': comparisons,
            'validation_assets_loaded': chosen is not None, 'validation': validation,
            'evaluation_assets_loaded': False, 'scientific_acceptance': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=False)
    start = time.monotonic(); torch.set_num_threads(4); torch.use_deterministic_algorithms(True)
    result = {'analytic': analytic_checks(), 'script_sha256': sha(__file__)}
    if args.root is not None: result['audit'] = audit(args.root, args.output)
    result.update(passed=True, wall_seconds=time.monotonic()-start)
    io.save(args.output/'checks.json', result)
    print({'passed': True, 'analytic': result['analytic'], 'wall_seconds': result['wall_seconds']}, flush=True)


if __name__ == '__main__': main()
