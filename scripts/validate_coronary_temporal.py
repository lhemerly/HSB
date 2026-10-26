#!/usr/bin/env python3
"""Independent temporal-metric algebra, frozen-control binding and field audit."""
import argparse
from pathlib import Path
import time

import numpy as np
import torch

import coronary_temporal_objective as temporal
import coronary_response_operator as response
import diagnose_coronary_representation as io
import finetune_coronary_regions as prior
import train_coronary_boundary as pipeline
import train_coronary_response as base
import train_coronary_temporal as training
import validate_coronary_response as operator
from prepare_coronary_reference import sha
from validate_coronary_finetune import independent_weights
from validate_coronary_representation import compare_metrics


def precision(flow, pressure, limit):
    # Independent full SVD, including left-null directions. Per-column norm
    # scaling is algebraically equivalent to RMS; its common factor cancels.
    x = np.column_stack([flow, pressure.reshape(len(flow), -1)]).astype(float)
    maximum = np.max(np.abs(x), axis=0); x = x[:, maximum > 0]/maximum[maximum > 0]
    if not x.shape[1] or limit == 1: return np.eye(len(flow))
    x /= np.linalg.norm(x, axis=0)
    u, singular, _ = np.linalg.svd(x, full_matrices=True)
    squared = np.zeros(len(flow)); squared[:len(singular)] = singular**2
    values = squared[0]/np.maximum(squared, squared[0]/limit)
    values /= np.mean(values)
    return (u*values) @ u.T


def analytic():
    rng = np.random.default_rng(2701)
    flow = rng.normal(size=(9, 6)); pressure = rng.normal(size=(9, 2, 3))
    flow[:, 1] = flow[:, 0]; flow[:, 2] = 0
    checks = 0
    for limit in [1., 10., 100., 10000.]:
        a, stats = temporal.fit(flow, pressure, 'train', limit)
        p = precision(flow, pressure, limit)
        np.testing.assert_allclose(a.T.astype(float) @ a, p, rtol=2e-5, atol=2e-6)
        eigenvalues = np.linalg.eigvalsh(a.T.astype(float) @ a)
        assert eigenvalues[0] > 0 and eigenvalues[-1]/eigenvalues[0] <= limit*(1+2e-4)
        np.testing.assert_allclose(eigenvalues.mean(), 1., rtol=1e-6)
        assert not stats['target_fields_used'] and not stats['inference_transform']; checks += 4
        error = torch.tensor(rng.normal(size=(9, 5, 4)), requires_grad=True)
        weight = torch.tensor(rng.uniform(.01, 1., size=(5, 4)))
        transform = torch.tensor(a, dtype=torch.float64)
        value = temporal.loss(error, weight, transform); value.backward()
        actual_p = a.T.astype(float) @ a
        expected = np.einsum('tnc,ts,snc,nc->', error.detach(), actual_p, error.detach(), weight)/(4*9)
        derivative = 2*np.einsum('ts,snc,nc->tnc', actual_p, error.detach(), weight)/(4*9)
        np.testing.assert_allclose(value.detach(), expected, rtol=1e-13)
        np.testing.assert_allclose(error.grad, derivative, rtol=1e-12, atol=1e-12); checks += 2
    a, _ = temporal.fit(flow, pressure, 'train', 100.)
    perm = rng.permutation(9)
    other, _ = temporal.fit(flow[perm], pressure[perm], 'train', 100.)
    np.testing.assert_allclose(other, a[perm][:, perm], rtol=1e-6, atol=1e-6); checks += 1
    other, _ = temporal.fit(flow*np.array([-2., .01, 5., 3., .2, 9.]), pressure[:, ::-1]*7., 'train', 100.)
    np.testing.assert_allclose(other, a, rtol=1e-6, atol=1e-6); checks += 1
    other, _ = temporal.fit(flow*1e200, pressure*1e-200, 'train', 100.)
    np.testing.assert_allclose(other, a, rtol=1e-6, atol=1e-6); checks += 1
    zero, _ = temporal.fit(np.zeros_like(flow), np.zeros_like(pressure), 'train', 100.)
    np.testing.assert_array_equal(zero, np.eye(9)); checks += 1
    identity, _ = temporal.fit(flow, pressure, 'train', 1.)
    np.testing.assert_array_equal(identity, np.eye(9)); checks += 1
    error = torch.tensor(rng.normal(size=(9, 5, 4)), dtype=torch.float32)
    weight = torch.tensor(rng.uniform(.01, 1., size=(5, 4)), dtype=torch.float32)
    np.testing.assert_array_equal(temporal.loss(error, weight, torch.from_numpy(identity)),
                                  (error.square()*weight[None]).sum(dim=(1, 2)).mean()/4); checks += 1
    bad = [(flow, pressure, split, 100.) for split in ['validation', 'evaluation_reserved']]
    bad += [(flow, pressure, 'train', x) for x in [0., .9, 10001., np.inf, np.nan]]
    bad += [(flow[:, :5], pressure, 'train', 100.), (flow[:2], pressure[:2], 'train', 100.),
            (flow, pressure[:, :, :2], 'train', 100.), (flow, pressure[:8], 'train', 100.),
            (flow*np.nan, pressure, 'train', 100.)]
    for args in bad:
        try: temporal.fit(*args)
        except AssertionError: checks += 1
        else: raise AssertionError('malformed temporal metric admitted')
    return {'temporal_checks': checks, 'operator': operator.analytic_checks()}


def audit(root):
    contract = io.read(root/'contract.json'); selection = io.read(root/'selection.json')
    done = io.read(root/'completion.json'); history = io.read(root/'progress.json')
    for name in ['contract', 'normalization', 'model']:
        assert sha(root/(name+'.json')) == selection[name+'_sha256']
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(root/'sources'/Path(path).name)
    old, control, binding = training.control_binding(); assert binding == contract['control_sha256']
    _, original, initial, config, manifest, source, cases, norm = prior.prepare(prior.INITIAL)
    assert initial == contract['initial_sha256'] and norm == io.read(root/'normalization.json')
    assert selection['case_schedule'] == control['case_schedule'][:contract['steps']]
    assert selection['control_comparison_matched'] == (contract['steps'] == old['steps_per_arm'])
    transforms = np.load(root/'temporal-transforms.npz', allow_pickle=False)
    stats = io.read(root/'temporal-statistics.json'); matrices = {}; weighted = {}
    for case, row in zip(cases, stats, strict=True):
        flow, pressure = (x.numpy() for x in case['response_conditions'])
        a, expected = temporal.fit(flow, pressure, 'train', contract['condition_limit'])
        assert row == {'case': case['case'], **expected}
        np.testing.assert_array_equal(a, transforms[case['case']])
        p = precision(flow, pressure, contract['condition_limit'])
        np.testing.assert_allclose(a.T.astype(float) @ a, p, rtol=2e-5, atol=2e-6)
        matrices[case['case']] = p
        w = independent_weights(case, norm, .1)
        np.testing.assert_allclose(w, case['loss_weight'], rtol=2e-7, atol=1e-12)
        weighted[case['case']] = w
    steps = [0]+[i for i in range(1, contract['steps']+1) if i % contract['report_every'] == 0 or i == contract['steps']]
    assert [r['step'] for r in history] == steps
    count = 0
    for row in history:
        path = root/f"prediction-{row['step']:04}.npz"; assert sha(path) == row['predictions_sha256']
        predictions = np.load(path, allow_pickle=False); raw_losses = []; temporal_losses = []; metrics = []
        for case, result in zip(cases, row['cases'], strict=True):
            assert result['case'] == case['case']
            pred = predictions[case['case']]; truth = case['truth'][case['frames']]
            pbase = case['p_base'][case['frames']]; pref = case['p_ref'][case['frames']]
            compare_metrics(pred, truth, pbase, pref, case['weights'], norm, result['metrics']['global'])
            for region in case['regions']:
                compare_metrics(pred, truth, pbase, pref, region['weights'], norm, result['metrics']['regions'][region['name']])
            error = (pred-truth)/np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
            w = weighted[case['case']]
            raw_loss = np.sum(error**2*w[None])/(4*len(error))
            loss = np.einsum('tnc,ts,snc,nc->', error, matrices[case['case']], error, w, optimize=True)/(4*len(error))
            np.testing.assert_allclose(raw_loss, result['loss'], rtol=3e-7, atol=1e-12)
            np.testing.assert_allclose(loss, result['temporal_loss'], rtol=3e-6, atol=1e-10)
            raw_losses.append(raw_loss); temporal_losses.append(loss)
            values = [result['metrics']['global'], *result['metrics']['regions'].values()]
            passed = all(m['velocity_relative_l2'] < .2 and m['pressure_difference_relative_l2'] < .3 for m in values)
            assert result['training_gate_passed'] == passed; metrics.extend(values); count += 1
            if row['step'] == 0:
                np.testing.assert_array_equal(pred, np.load(prior.INITIAL/f"prediction-{original['selected_step']:04}.npz")[case['case']])
        np.testing.assert_allclose(row['training_score'], np.mean(raw_losses), rtol=3e-7, atol=1e-12)
        np.testing.assert_allclose(row['temporal_score'], np.mean(temporal_losses), rtol=3e-6, atol=1e-10)
        v = max(m['velocity_relative_l2'] for m in metrics); p = max(m['pressure_difference_relative_l2'] for m in metrics)
        gate = {'maximum_velocity_relative_l2': v, 'maximum_pressure_difference_relative_l2': p,
                'maximum_threshold_ratio': max(v/.2, p/.3), 'passed': v < .2 and p < .3}
        assert row['absolute_gate'] == gate and row['training_gate_passed'] == gate['passed']
    assert selection['selected_step'] == contract['steps'] and selection['report'] == history[-1]
    record = io.read(root/'model.json'); model = response.load_model(record); parity = []
    with np.load(root/f"prediction-{contract['steps']:04}.npz") as final:
        for case in cases:
            np.testing.assert_array_equal(response.predict(model, case, norm), final[case['case']])
            a, b, stages = operator.reference_kernels(record, case['response_graph'])
            with torch.inference_mode():
                kernels = model.kernels(case['response_graph'])
                raw = model(case['response_graph'], *case['response_conditions']).numpy()
            np.testing.assert_array_equal(a, kernels[0]); np.testing.assert_array_equal(b, kernels[1])
            reference = operator.explicit_contraction(a.numpy(), b.numpy(), *(x.numpy() for x in case['response_conditions']))
            np.testing.assert_allclose(raw, reference, rtol=3e-5, atol=2e-5)
            parity.append({'case': case['case'], 'replay_exact': True, 'kernels_exact': True,
                'independent_geometry_stages': stages, 'contraction_f64_max_absolute_error': float(np.max(np.abs(raw-reference)))})
    validation = None
    if history[-1]['absolute_gate']['passed']:
        assert selection['created_unix_ns'] < done['finished_unix_ns']
        case = base.load_case(next(x for x in manifest['cases'] if x['split'] == 'validation'), source, config)
        pipeline.regional.attach(cases+[case], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        case['response_graph'] = response.prepare_graph(case, norm)
        pred = response.predict(model, case, norm); baselines, _ = pipeline.baselines(case, cases, norm)
        validation = pipeline.assess(pred, case, norm, baselines); assert validation == io.read(root/'validation.json')
        saved = np.load(root/'validation-predictions.npz'); np.testing.assert_array_equal(saved['prediction'], pred)
        for name, value in baselines.items(): np.testing.assert_array_equal(saved[name], value)
        assert done['validation_gate_passed'] == validation['conditional_reconstruction_gate_passed']
    else:
        assert not list(root.glob('validation*')) and not done['validation_gate_passed']
    assert done['validation_assets_loaded'] == (validation is not None)
    assert not done['evaluation_assets_loaded'] and not list(source.rglob('*0143*'))
    assert all(sha(p) == h for p,h in contract['sources_sha256'].items())
    return {'reported_case_trajectories_checked': count, 'parity': parity, 'final_cases': history[-1]['cases'],
        'absolute_gate': history[-1]['absolute_gate'], 'matched_control': selection['control_comparison_matched'],
        'control_absolute_gate': control['endpoints']['control']['absolute_gate'],
        'validation_assets_loaded': validation is not None, 'validation': validation,
        'evaluation_assets_loaded': False, 'scientific_acceptance': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path); parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(4); torch.use_deterministic_algorithms(True); started = time.monotonic()
    result = {'analytic': analytic(), 'script_sha256': sha(__file__)}
    if args.root: result['audit'] = audit(args.root)
    result.update(passed=True, wall_seconds=time.monotonic()-started)
    io.save(args.output/'checks.json', result)
    print({'passed': True, 'analytic': result['analytic'], 'wall_seconds': result['wall_seconds']}, flush=True)


if __name__ == '__main__': main()
