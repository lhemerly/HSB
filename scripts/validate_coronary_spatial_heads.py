#!/usr/bin/env python3
"""Audit wider affine residual heads, additive bases, QR/SVD solves and fields."""
import argparse
from pathlib import Path
import time

import numpy as np
import scipy.linalg
import torch

import coronary_spatial_heads as linear
import coronary_spatial_response as spatial
import coronary_response_operator as response
import diagnose_coronary_representation as io
import fit_coronary_spatial_heads as training
import train_coronary_boundary as pipeline
import train_coronary_response as base
import validate_coronary_response as operator
import validate_coronary_spatial as independent
from prepare_coronary_reference import sha
from validate_coronary_linear_heads import design, reference_solve
from validate_coronary_finetune import independent_weights
from validate_coronary_representation import compare_metrics


def fixed_field(context, flow, pressure):
    return operator.explicit_contraction(context['flow_base'].numpy(), context['pressure_base'].numpy(), flow, pressure)


def capture(model, context):
    captured = []
    def hook(module, args): captured.append(args[0].detach().clone())
    handles = [d.layers[-1].register_forward_pre_hook(hook) for d in [model.flow_decoder, model.pressure_decoder]]
    try:
        with torch.inference_mode(): model.kernels(context)
    finally:
        for handle in handles: handle.remove()
    f, p = [np.column_stack([x.numpy(), np.ones(len(x), dtype=np.float32)]) for x in captured]
    return f, p.reshape(context['n'], context['outlets'], -1)


def analytic():
    torch.manual_seed(81); rng = np.random.default_rng(81); checks = 0
    case, norm = operator.fixture(); graph = response.prepare_graph(case, norm)
    q, pressure = (x.numpy() for x in response.conditions(case, norm))
    for width in [16, 128]:
        for mode in spatial.MODES:
            model = spatial.SpatialResponse(response.ResponseModel(8, 2).export(), mode, width).eval()
            context = model.context(graph); original = model.export(); c = linear.coefficients(model)
            f, p = linear.features(model, context); expected = capture(model, context)
            np.testing.assert_array_equal(f, expected[0]); np.testing.assert_array_equal(p, expected[1]); checks += 2
            fixed = fixed_field(context, q, pressure)
            np.testing.assert_allclose(fixed, linear.base_field(context, q, pressure), rtol=1e-12, atol=1e-12); checks += 1
            for values in [c, c+rng.normal(size=c.shape)*.1]:
                linear.install(model, values); coeff = linear.coefficients(model)
                assert linear.frozen_record(model.export()) == linear.frozen_record(original); checks += 1
                with torch.inference_mode(): raw = model(context, *response.conditions(case, norm)).numpy()
                for t in range(len(q)):
                    a = linear.design(f, p, q[t], pressure[t]); b = design(f, p, q[t], pressure[t])
                    np.testing.assert_allclose(a, b, rtol=1e-12, atol=1e-12)
                    np.testing.assert_allclose(raw[t], fixed[t]+b @ coeff, rtol=3e-5, atol=2e-5); checks += 2
            linear.install(model, c); assert model.export() == original; checks += 1
    x = rng.normal(size=(83, 12)); x[:, -1] = x[:, 0]+x[:, 1]
    x[:, 2] *= 1e-7; y = rng.normal(size=(83, 3)); w = rng.uniform(.01, 1., 83); w[0] = 0
    reference = scipy.linalg.qr(np.column_stack([x, y])*np.sqrt(w)[:, None], mode='economic')[1]
    for block in [7, 31]:
        factor = linear.Factor(12, 3)
        for start in range(0, len(x), block): factor.add(x[start:start+block], y[start:start+block], w[start:start+block], 'train')
        np.testing.assert_allclose(factor.r.T @ factor.r, reference.T @ reference, rtol=1e-12, atol=1e-12); checks += 1
        for cutoff in training.CUTOFFS:
            result, stats = factor.solve(cutoff); expected, rank, _, _ = reference_solve(reference, 12, cutoff)
            np.testing.assert_allclose(x @ result, x @ expected, rtol=1e-7, atol=1e-7)
            assert rank == stats['rank'] and stats['retained_condition'] < 1/cutoff
            assert stats['weighted_residual_after'] <= stats['weighted_residual_before']*(1+1e-12); checks += 3
    assert linear.Factor(1161, 4).columns == 1161; checks += 1
    bad = [lambda: linear.Factor(1162, 1), lambda: linear.Factor(2, 0),
           lambda: linear.Factor(12, 3).solve(.001), lambda: factor.solve(0.), lambda: factor.solve(np.nan),
           lambda: factor.solve(.1), lambda: factor.add(x, y, -w, 'train'),
           lambda: factor.add(x, y, np.zeros_like(w), 'train'), lambda: factor.add(x*np.nan, y, w, 'train'),
           lambda: factor.add(x, y, w, 'validation'), lambda: factor.add(x, y, w, 'evaluation_reserved'),
           lambda: linear.design(f, p, q[0, :5], pressure[0]), lambda: linear.design(f, p, q[0]*np.nan, pressure[0]),
           lambda: linear.design(np.zeros((5,130)), np.zeros((5,2,130)), q[0], pressure[0]),
           lambda: linear.install(model, c[:2]), lambda: linear.base_field(context, q, pressure[:1])]
    for fn in bad:
        try: fn()
        except AssertionError: checks += 1
        else: raise AssertionError('malformed affine residual fit admitted')
    return {'affine_residual_checks': checks, 'spatial': independent.analytic()}


def audit_arm(root, mode, control, cases, norm, original, reports, graphs):
    record = original.export(); coeff = linear.coefficients(original); columns = len(coeff)
    factors = np.load(root/'factors.npz'); np.testing.assert_array_equal(coeff, factors['original_coefficients'])
    caches = {}; stage_counts = {}; rows = io.read(root/'features.json')
    for case, row in zip(cases, rows, strict=True):
        assert row['case'] == case['case']; path = root/'features'/(case['case']+'.npz')
        assert sha(path) == row['features_sha256']
        saved = np.load(path); f, p = capture(original, case['response_graph'])
        context = case['response_graph']
        assert context['base_fingerprint'] == row['base_fingerprint']
        expected, stages = independent.reference_context(record, graphs[case['case']])
        stage_counts[case['case']] = stages
        for key in ['flow_base', 'pressure_base']:
            np.testing.assert_array_equal(saved[key], context[key])
            np.testing.assert_allclose(saved[key], expected[key], rtol=2e-7, atol=2e-7)
        np.testing.assert_array_equal(f, saved['flow_features']); np.testing.assert_array_equal(p, saved['pressure_features'])
        for key, value in zip(['flow','pressure'], case['response_conditions'], strict=True): np.testing.assert_array_equal(saved[key], value)
        np.testing.assert_allclose(case['loss_weight'], independent_weights(case, norm, .1), rtol=2e-7, atol=1e-12)
        caches[case['case']] = (f, p)
    # Independent QR implementation, entire-case blocks, reversed case/frame
    # order. This checks weak singular directions without squaring conditioning.
    reference = {'velocity': np.zeros((0, columns+3)), 'pressure': np.zeros((0, columns+1))}
    for case in reversed(cases):
        f, p = caches[case['case']]; q, boundary = (x.numpy() for x in case['response_conditions'])
        a = np.concatenate([design(f, p, q[t], boundary[t]) for t in reversed(range(len(q)))])
        truth = case['truth'][case['frames']].copy(); truth[:, :, 3] -= case['p_base'][case['frames']]
        truth /= [norm['velocity_scale']]*3+[norm['pressure_scale']]
        fixed = fixed_field(case['response_graph'], q, boundary)
        residual = (truth-fixed)[::-1].reshape(-1, 4)-a @ coeff
        weights = np.tile(case['loss_weight'].numpy().astype(float)/(4*len(cases)*len(q)), (len(q), 1))
        for name, channels in [('velocity', slice(0,3)), ('pressure', slice(3,4))]:
            w = weights[:, 0 if name == 'velocity' else 3]
            block = np.column_stack([a, residual[:, channels]])*np.sqrt(w)[:, None]
            joined = np.vstack([reference[name], block])
            width = columns+(3 if name == 'velocity' else 1)
            reference[name] = scipy.linalg.qr(joined, mode='r', overwrite_a=True, check_finite=False)[0][:width].copy()
        print('Independent factor case',case['case'],flush=True)
    gram_errors = {}
    for name in reference:
        expected = reference[name].T @ reference[name]; actual = factors[name].T @ factors[name]
        error = float(np.max(np.abs(expected-actual))/max(1.,np.max(np.abs(expected))))
        assert error < 1e-10; gram_errors[name] = error
    results = {}; solved = {}; count = 0
    for name, row in reports.items():
        directory = root/name; assert row == io.read(directory/'report.json')
        assert sha(directory/'model.json') == row['model_sha256'] and sha(directory/'prediction-0000.npz') == row['predictions_sha256']
        model_record = io.read(directory/'model.json'); model = spatial.load_model(model_record)
        assert linear.frozen_record(model_record) == linear.frozen_record(record)
        actual_coeff = linear.coefficients(model)
        if name == 'initial':
            assert model_record == record and row['cases'] == control['endpoints'][mode]['report']['cases']
        else:
            cutoff = float(name.removeprefix('rcond-')); assert cutoff in training.CUTOFFS
            expected = []; stats = io.read(directory/'solve.json'); arrays = np.load(directory/'solve.npz')
            for group in ['velocity', 'pressure']:
                delta, rank, singular, scale = reference_solve(reference[group], columns, cutoff)
                expected.append(delta); assert stats[group]['rank'] == rank
                np.testing.assert_allclose(stats[group]['scales'], scale, rtol=1e-10, atol=1e-12)
                np.testing.assert_allclose(stats[group]['singular_values'], singular, rtol=2e-6, atol=1e-10)
                assert stats[group]['retained_condition'] <= 1/cutoff
            expected = coeff+np.column_stack(expected)
            np.testing.assert_allclose(arrays['requested_coefficients'], expected, rtol=2e-6, atol=2e-6)
            np.testing.assert_array_equal(actual_coeff, arrays['requested_coefficients'].astype(np.float32).astype(float))
            np.testing.assert_array_equal(actual_coeff, arrays['exported_coefficients'])
            solved[name] = {'velocity_rank': stats['velocity']['rank'], 'pressure_rank': stats['pressure']['rank'],
                            'independent_coefficient_max_difference': float(np.max(np.abs(arrays['requested_coefficients']-expected)))}
        predictions = np.load(directory/'prediction-0000.npz'); losses = []; values = []; parity = []
        for case, metric, numerical in zip(cases, row['cases'], row['linear_realization'], strict=True):
            assert metric['case'] == numerical['case'] == case['case']
            pred = predictions[case['case']]; truth = case['truth'][case['frames']]
            compare_metrics(pred, truth, case['p_base'][case['frames']], case['p_ref'][case['frames']], case['weights'], norm, metric['metrics']['global'])
            for region in case['regions']:
                compare_metrics(pred, truth, case['p_base'][case['frames']], case['p_ref'][case['frames']], region['weights'], norm, metric['metrics']['regions'][region['name']])
            error = (pred-truth)/np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
            loss = np.sum(error**2*case['loss_weight'].numpy()[None])/(4*len(error))
            np.testing.assert_allclose(loss, metric['loss'], rtol=1e-12, atol=1e-12); losses.append(loss)
            metrics = [metric['metrics']['global'], *metric['metrics']['regions'].values()]; values.extend(metrics)
            assert metric['training_gate_passed'] == all(m['velocity_relative_l2'] < .2 and m['pressure_difference_relative_l2'] < .3 for m in metrics)
            np.testing.assert_array_equal(response.predict(model, case, norm), pred)
            if name == 'initial':
                with np.load(training.INITIAL/mode/f"prediction-{control['selected_step']:04}.npz") as prior:
                    np.testing.assert_array_equal(pred, prior[case['case']])
            a, b = independent.reference_kernels(model_record, case['response_graph']); stages = stage_counts[case['case']]
            with torch.inference_mode():
                kernels = model.kernels(case['response_graph']); raw = model(case['response_graph'], *case['response_conditions']).numpy()
            np.testing.assert_array_equal(a, kernels[0]); np.testing.assert_array_equal(b, kernels[1])
            f, p = caches[case['case']]; q, boundary = (x.numpy() for x in case['response_conditions'])
            mathematical = fixed_field(case['response_graph'], q, boundary)+np.stack([design(f,p,x,y) @ actual_coeff for x,y in zip(q,boundary,strict=True)])
            physical_raw = pred.copy(); physical_raw[:, :, 3] -= case['p_base'][case['frames']]
            physical_raw /= [norm['velocity_scale']]*3+[norm['pressure_scale']]
            realized = bool(np.allclose(physical_raw, mathematical, rtol=3e-5, atol=2e-5))
            assert numerical['passed'] == realized
            np.testing.assert_allclose(numerical['maximum_normalized_realization_error'], np.max(np.abs(physical_raw-mathematical)), rtol=1e-5, atol=1e-9)
            contraction = operator.explicit_contraction(a.numpy(), b.numpy(), q, boundary)
            if row['numerical_gate_passed']:
                np.testing.assert_allclose(raw, contraction, rtol=3e-5, atol=2e-5)
            parity.append({'case':case['case'],'replay_exact':True,'kernels_exact':True,'independent_geometry_stages':stages,
                           'linear_realization_passed':realized,'contraction_f64_max_absolute_error':float(np.max(np.abs(raw-contraction)))})
            count += 1
        np.testing.assert_allclose(row['training_score'],np.mean(losses),rtol=1e-12,atol=1e-12)
        v=max(m['velocity_relative_l2'] for m in values);p=max(m['pressure_difference_relative_l2'] for m in values)
        assert row['absolute_gate']=={'maximum_velocity_relative_l2':v,'maximum_pressure_difference_relative_l2':p,'maximum_threshold_ratio':max(v/.2,p/.3),'passed':v<.2 and p<.3}
        assert row['training_gate_passed']==row['absolute_gate']['passed']
        assert row['numerical_gate_passed']==all(x['linear_realization_passed'] for x in parity)
        results[name]={'absolute_gate':row['absolute_gate'],'numerical_gate_passed':row['numerical_gate_passed'],'score':row['training_score'],'parity':parity}
    return results, solved, gram_errors, count


def audit(root):
    contract = io.read(root/'contract.json'); selection = io.read(root/'selection.json'); done = io.read(root/'completion.json')
    for name in ['contract', 'normalization', 'model']:
        assert sha(root/(name+'.json')) == selection[name+'_sha256']
    assert contract['cutoffs'] == training.CUTOFFS and contract['arms'] == spatial.MODES
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(root/'sources'/Path(path).name)
    initial, binding, config, manifest, source, cases, norm, originals = training.prepare()
    assert binding == contract['initial_sha256'] and norm == io.read(root/'normalization.json')
    graphs = {c['case']: c['response_graph'] for c in cases}; results = {}; solves = {}; grams = {}; count = 0
    names = ['initial']+[f'rcond-{x:.0e}' for x in training.CUTOFFS]
    assert set(selection['reports']) == {mode+'/'+name for mode in spatial.MODES for name in names}
    assert set(selection['factors_sha256']) == set(spatial.MODES)
    for mode, model in originals.items():
        assert sha(root/mode/'factors.npz') == selection['factors_sha256'][mode]
        for case in cases: case['response_graph'] = model.context(graphs[case['case']])
        reports = {name: selection['reports'][mode+'/'+name] for name in names}
        arm, solved, gram, checked = audit_arm(root/mode, mode, initial, cases, norm, model, reports, graphs)
        results.update({mode+'/'+name: value for name, value in arm.items()})
        solves[mode] = solved; grams[mode] = gram; count += checked
    eligible = [n for n,r in results.items() if r['numerical_gate_passed'] and r['absolute_gate']['passed']]
    if not eligible: eligible = [n for n,r in results.items() if r['numerical_gate_passed']]
    chosen = min(eligible, key=lambda n: (results[n]['score'], n))
    assert selection['selected'] == done['selected'] == chosen and sha(root/'model.json') == sha(root/chosen/'model.json')
    validation = None
    if results[chosen]['absolute_gate']['passed']:
        assert selection['created_unix_ns'] < done['finished_unix_ns']
        model = spatial.load_model(io.read(root/'model.json'))
        case = base.load_case(next(x for x in manifest['cases'] if x['split'] == 'validation'), source, config)
        pipeline.regional.attach(cases+[case], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        case['response_graph'] = model.context(response.prepare_graph(case, norm))
        pred = response.predict(model, case, norm); baselines, _ = pipeline.baselines(case, cases, norm)
        validation = pipeline.assess(pred, case, norm, baselines); assert validation == io.read(root/'validation.json')
        saved = np.load(root/'validation-predictions.npz'); np.testing.assert_array_equal(pred, saved['prediction'])
        for name, value in baselines.items(): np.testing.assert_array_equal(value, saved[name])
        assert done['validation_gate_passed'] == validation['conditional_reconstruction_gate_passed']
    else: assert not list(root.glob('validation*')) and not done['validation_gate_passed']
    assert done['validation_assets_loaded'] == (validation is not None)
    assert not done['evaluation_assets_loaded'] and not list(source.rglob('*0143*'))
    assert all(sha(p) == h for p,h in contract['sources_sha256'].items())
    return {'selected': chosen, 'reported_case_trajectories_checked': count, 'independent_factor_gram_errors': grams,
            'independent_solves': solves, 'candidates': results, 'validation_assets_loaded': validation is not None,
            'validation': validation, 'evaluation_assets_loaded': False, 'scientific_acceptance': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path); parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=False)
    torch.set_num_threads(4); torch.use_deterministic_algorithms(True); started = time.monotonic()
    result = {'analytic': analytic(), 'script_sha256': sha(__file__)}
    if args.root: result['audit'] = audit(args.root)
    result.update(passed=True, wall_seconds=time.monotonic()-started); io.save(args.output/'checks.json', result)
    print({'passed': True, 'analytic': result['analytic'], 'wall_seconds': result['wall_seconds']}, flush=True)


if __name__ == '__main__': main()
