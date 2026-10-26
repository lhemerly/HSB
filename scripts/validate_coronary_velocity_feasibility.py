#!/usr/bin/env python3
"""Independent regional affine-minimum and exported-field audit."""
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
import diagnose_coronary_velocity_feasibility as diagnostic
import validate_coronary_spatial as independent
import validate_coronary_spatial_heads as heads
from prepare_coronary_reference import sha
from validate_coronary_linear_heads import design
from validate_coronary_representation import compare_metrics


def reference(a, b, cutoff):
    scale = np.sqrt(np.sum(a*a, axis=0)); active = scale > 0
    matrix = a[:, active]/scale[active]
    # Reversed row order and LAPACK's separate SVD least-squares driver.
    q, r = scipy.linalg.qr(matrix[::-1], mode='economic')
    values, _, rank, singular = scipy.linalg.lstsq(r, q.T @ b[::-1], cond=cutoff, lapack_driver='gelsd')
    result = np.zeros((a.shape[1], 3)); result[active] = values/scale[active, None]
    return result, rank, singular


def analytic():
    rng = np.random.default_rng(592); checks = 0; maximum_prediction_error = 0.
    for nodes, columns in [(23, 7), (3, 17)]:
        x = rng.normal(size=(4, nodes, columns)); truth = rng.normal(size=(4, nodes, 3))
        residual = rng.normal(size=truth.shape); weight = rng.uniform(.1, 1, nodes); weight[0] = 0; weight /= weight.sum()
        for kind in ['full', 'zero', 'dependent']:
            a0 = x.copy()
            if kind == 'zero': a0[:, :, -1] = 0
            if kind == 'dependent': a0[:, :, -1] = a0[:, :, 0]+2*a0[:, :, 1]
            a, b = diagnostic.weighted_system(a0, residual, truth, weight, 'train')
            _, _, _, values, rows = diagnostic.solve(a, b)
            signal = sum(weight[n]*float(truth[t,n] @ truth[t,n]) for t in range(4) for n in range(nodes))
            for delta, row in zip(values, rows, strict=True):
                expected, rank, _ = reference(a, b, row['cutoff'])
                error = float(np.max(np.abs(a @ (delta-expected)))); maximum_prediction_error = max(maximum_prediction_error,error)
                np.testing.assert_allclose(a @ delta, a @ expected, rtol=1e-9, atol=1e-9)
                direct = sum(weight[n]*float((a0[t,n] @ delta-residual[t,n]) @ (a0[t,n] @ delta-residual[t,n])) for t in range(4) for n in range(nodes))
                np.testing.assert_allclose(row['velocity_relative_l2']**2, direct/signal, rtol=1e-10, atol=1e-13)
                assert rank == row['rank'] and row['velocity_relative_l2'] <= row['initial_velocity_relative_l2']+1e-12
                checks += 4
    # Authored irreducible system: the first three rows are representable,
    # while the last two rows have no feature support.
    a = np.vstack([np.eye(3), np.zeros((2,3))]); b = np.ones((5,3))
    _, _, _, _, rows = diagnostic.solve(a,b)
    for row in rows:
        np.testing.assert_allclose(row['velocity_relative_l2'], np.sqrt(6), atol=1e-14)
        assert row['full_active_column_rank'] and row['relative_stationarity'] < 1e-14; checks += 2
    bad = [lambda: diagnostic.weighted_system(x, residual, truth, weight, 'validation'),
           lambda: diagnostic.weighted_system(x, residual, truth, weight, 'evaluation_reserved'),
           lambda: diagnostic.weighted_system(x, residual, truth, -weight, 'train'),
           lambda: diagnostic.weighted_system(x, residual, truth*0, weight, 'train'),
           lambda: diagnostic.weighted_system(x*np.nan, residual, truth, weight, 'train'),
           lambda: diagnostic.weighted_system(x, residual[:1], truth, weight, 'train'),
           lambda: diagnostic.solve(np.zeros((5,3)), b), lambda: diagnostic.solve(a, b*np.nan)]
    for fn in bad:
        try: fn()
        except AssertionError: checks += 1
        else: raise AssertionError('malformed/held-out system accepted')
    return {'checks': checks, 'maximum_independent_weighted_prediction_error': maximum_prediction_error}


def audit(root):
    contract = io.read(root/'contract.json'); completion = io.read(root/'completion.json')
    assert completion['sources_unchanged'] and completion['initial_unchanged']
    assert not completion['validation_assets_loaded'] and not completion['evaluation_assets_loaded'] and not completion['candidate_selected']
    for p,h in contract['sources_sha256'].items(): assert sha(p) == h == sha(root/'sources'/Path(p).name)
    selected, bound, _, _, source, cases, norm, model, contexts, caches = diagnostic.prepare()
    assert bound == contract['initial_sha256'] and norm == io.read(root/'normalization.json')
    original = model.export(); coefficient = linear.coefficients(model); case_map = {c['case']: c for c in cases}
    graphs = {c['case']: c['response_graph'] for c in cases}; stages = {}; counts = 0; maximum = 0.; maximum_realization = 0.
    for case in cases:
        key = case['case']; context, stages[key] = independent.reference_context(original, graphs[key])
        for k in ['flow_base','pressure_base','flow_input','pressure_input']:
            np.testing.assert_allclose(context[k], contexts[key][k], rtol=2e-7, atol=2e-7)
        f,p = heads.capture(model,contexts[key]); np.testing.assert_array_equal(f,caches[key][0]); np.testing.assert_array_equal(p,caches[key][1])
        case['response_graph'] = contexts[key]
    failed = [[c['case'], name] for c in selected['reports'][selected['selected']]['cases'] for name,m in c['metrics']['regions'].items() if m['velocity_relative_l2'] >= .2]
    assert failed == contract['regions'] == [[r['case'],r['region']] for r in completion['regions']]
    for row in completion['regions']:
        case = case_map[row['case']]; name = row['region']; directory = root/(case['case']+'-'+name)
        assert row == io.read(directory/'report.json') and row['solve_sha256'] == sha(directory/'solve.npz')
        saved = np.load(directory/'solve.npz'); np.testing.assert_array_equal(coefficient,saved['initial_coefficients'])
        f,p = caches[case['case']]; q,boundary = (x.numpy() for x in case['response_conditions'])
        matrix = np.stack([design(f,p,qt,pt) for qt,pt in zip(q,boundary,strict=True)])
        fixed = heads.fixed_field(contexts[case['case']],q,boundary)[:, :, :3]
        truth = case['truth'][case['frames'],:,:3]/norm['velocity_scale']
        residual = truth-fixed-matrix @ coefficient[:, :3]
        region = next(r for r in case['regions'] if r['name'] == name); w = region['weights']; positive = np.flatnonzero(w > 0)
        assert row['selection_sha256'] == region['selection_sha256']
        energy = np.sum(truth*truth*w[None,:,None])
        a = np.concatenate([matrix[t,positive]*np.sqrt(w[positive]/energy)[:,None] for t in range(len(q))])
        b = np.concatenate([residual[t,positive]*np.sqrt(w[positive]/energy)[:,None] for t in range(len(q))])
        assert row['rows'] == len(a) and row['columns'] == a.shape[1]
        np.testing.assert_allclose(saved['scales'],np.linalg.norm(a,axis=0),rtol=1e-13,atol=1e-14)
        active = saved['scales'] > 0; augmented = np.column_stack([a[:,active]/saved['scales'][active],b])
        np.testing.assert_allclose(saved['factor'].T @ saved['factor'],augmented.T @ augmented,rtol=2e-11,atol=2e-12)
        for i, fit in enumerate(row['fits']):
            delta,rank,singular = reference(a,b,fit['cutoff']); recorded = saved['deltas'][i]
            assert rank == fit['rank'] and fit['cutoff'] == diagnostic.CUTOFFS[i]
            discrepancy = float(np.max(np.abs(a @ (delta-recorded)))); maximum = max(maximum,discrepancy)
            np.testing.assert_allclose(a @ delta,a @ recorded,rtol=2e-6,atol=2e-8)
            np.testing.assert_allclose(np.linalg.norm(a @ delta-b),fit['velocity_relative_l2'],rtol=1e-8,atol=1e-10)
            target = directory/f"rcond-{fit['cutoff']:.0e}"; report = io.read(target/'report.json')
            assert report == fit['exported_report'] and sha(target/'model.json') == report['model_sha256'] and sha(target/'prediction-0000.npz') == report['predictions_sha256']
            candidate = spatial.load_model(io.read(target/'model.json')); values = linear.coefficients(candidate)
            assert linear.frozen_record(candidate.export()) == linear.frozen_record(original)
            expected = coefficient.copy(); expected[:, :3] += recorded
            np.testing.assert_array_equal(values,expected.astype(np.float32)); np.testing.assert_array_equal(values[:,3],coefficient[:,3])
            losses = []; numerical = []
            with np.load(target/'prediction-0000.npz') as predictions:
                for c, metrics in zip(cases,report['cases'],strict=True):
                    key = c['case']; prediction = predictions[key]; replay = response.predict(candidate,c,norm)
                    np.testing.assert_array_equal(prediction,replay); assert metrics['case'] == key
                    reference_truth = c['truth'][c['frames']]
                    args = (prediction,reference_truth,c['p_base'][c['frames']],c['p_ref'][c['frames']])
                    compare_metrics(*args,c['weights'],norm,metrics['metrics']['global'])
                    for r in c['regions']: compare_metrics(*args,r['weights'],norm,metrics['metrics']['regions'][r['name']])
                    error = (prediction-reference_truth)/([norm['velocity_scale']]*3+[norm['pressure_scale']])
                    losses.append(float(np.mean(np.sum(error**2*c['loss_weight'].numpy()[None],axis=(1,2)))/4))
                    np.testing.assert_allclose(losses[-1],metrics['loss'],rtol=2e-13,atol=1e-13)
                    kernels = independent.reference_kernels(candidate.export(),contexts[key])
                    flow,pressure = (x.numpy() for x in c['response_conditions'])
                    raw = heads.operator.explicit_contraction(kernels[0].numpy(),kernels[1].numpy(),flow,pressure)
                    actual = prediction.copy(); actual[:,:,3] -= c['p_base'][c['frames']]; actual /= [norm['velocity_scale']]*3+[norm['pressure_scale']]
                    realization_error = float(np.max(np.abs(raw-actual))); maximum_realization = max(maximum_realization,realization_error)
                    # Numerical failures are evidence, never hidden by this audit.
                    ff,pp = caches[key]
                    field = heads.fixed_field(contexts[key],flow,pressure)+np.stack([design(ff,pp,qt,pt) @ values for qt,pt in zip(flow,pressure,strict=True)])
                    numerical.append(bool(np.allclose(actual,field,rtol=3e-5,atol=2e-5)))
                    counts += 1
            np.testing.assert_allclose(report['training_score'],np.mean(losses),rtol=1e-13)
            all_metrics = [m for c in report['cases'] for m in [c['metrics']['global'],*c['metrics']['regions'].values()]]
            velocity = max(m['velocity_relative_l2'] for m in all_metrics); pressure = max(m['pressure_difference_relative_l2'] for m in all_metrics)
            assert report['absolute_gate']['maximum_velocity_relative_l2'] == velocity and report['absolute_gate']['maximum_pressure_difference_relative_l2'] == pressure
            assert report['absolute_gate']['passed'] == (velocity < .2 and pressure < .3)
            assert report['numerical_gate_passed'] == all(numerical)
            target_metric = next(c for c in report['cases'] if c['case'] == case['case'])['metrics']['regions'][name]['velocity_relative_l2']
            assert target_metric == fit['exported_target_region_velocity']
        print('Audited',case['case'],name,flush=True)
    assert not list(source.rglob('*0143*')) and not list(root.glob('*validation*'))
    return {'passed':True,'case_trajectories':counts,'independent_context_stages':stages,
            'maximum_independent_weighted_prediction_error':maximum,'maximum_normalized_contraction_error':maximum_realization,
            'validation_assets_loaded':False,'evaluation_assets_loaded':False,'candidate_selected':False,'scientific_acceptance':False}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path);p.add_argument('--output',type=Path,required=True)
    args=p.parse_args();args.output.mkdir(parents=True,exist_ok=False);start=time.monotonic()
    torch.set_num_threads(4);torch.use_deterministic_algorithms(True)
    result={'analytic':analytic(),'passed':True}
    if args.root:result['audit']=audit(args.root)
    result['wall_seconds']=time.monotonic()-start;io.save(args.output/'checks.json',result);print(result,flush=True)


if __name__ == '__main__':main()
