#!/usr/bin/env python3
"""Independent ridge, fold isolation, field-metric and frozen-model checks."""
import argparse
import json
from pathlib import Path
import time

import numpy as np
import torch

import diagnose_coronary_representation as diagnostic
import train_coronary_boundary as pipeline
from meshgraphnet_reference import evaluate, matrix, SCHEMA
from prepare_coronary_reference import sha


def independent_ridge(x, y, fit, query):
    """Augmented least-squares formulation, distinct from production SVD filter."""
    mean = np.mean(x[fit], axis=0)
    scale = np.sqrt(np.mean((x[fit]-mean)**2, axis=0))
    active = scale > 1e-12*np.maximum(1., np.max(np.abs(x[fit]), axis=0))
    scale[~active] = 1.
    a = (x[fit]-mean)/scale * active
    # An explicit intercept is unpenalized; inactive columns remain zero.
    a = np.column_stack([np.ones(len(fit)), a])
    penalty = np.eye(a.shape[1])*np.sqrt(diagnostic.RIDGE*len(fit))
    penalty[0, 0] = 0
    augmented = np.concatenate([a, penalty])
    labels = np.concatenate([y[fit], np.zeros((a.shape[1], y.shape[1]))])
    coefficients = np.linalg.lstsq(augmented, labels, rcond=None)[0]
    query_a = np.column_stack([np.ones(len(query)), (x[query]-mean)/scale*active])
    return query_a@coefficients


def analytic_checks():
    rng = np.random.default_rng(1729)
    cases = [rng.normal(size=(18, 3)), rng.normal(size=(18, 30)),
             np.ones((18, 4)), np.repeat(rng.normal(size=(18, 1)), 5, axis=1)]
    checks = 0
    for x in cases:
        y = rng.normal(size=(18, 12))
        actual, folds = diagnostic.blocked_predictions(x, y)
        covered = []
        for fit, query, _ in folds:
            expected = independent_ridge(x, y, fit, query)
            np.testing.assert_allclose(actual[query], expected, rtol=2e-10, atol=1e-10)
            # Withheld field values never influence a fold's fitted coefficients.
            changed = y.copy()
            changed[query] = 1e9
            repeated, _ = diagnostic.ridge_predict(x, changed, fit, query)
            np.testing.assert_array_equal(actual[query], repeated)
            covered.extend(query.tolist())
            checks += 2
        assert sorted(covered) == list(range(len(x))) and len(set(covered)) == len(x)
        checks += 1
    # A held-out boundary extreme cannot enter the training-fold statistics.
    x = rng.normal(size=(18, 4)); y = rng.normal(size=(18, 2))
    fit = np.arange(3, 18); query = np.arange(3)
    _, before = diagnostic.ridge_predict(x, y, fit, query)
    x[query] = 1e12
    _, after = diagnostic.ridge_predict(x, y, fit, query)
    for key in before:
        np.testing.assert_array_equal(before[key], after[key]); checks += 1
    pressure = rng.normal(size=(20, 4))
    case = {'split': 'train', 'frames': list(range(2, 20)), 'speed': rng.normal(size=20),
            'outlet_pressure': pressure, 'p_ref': pressure.mean(axis=1)}
    offset = rng.normal(size=20)*100
    shifted = case | {'outlet_pressure': pressure+offset[:, None], 'p_ref': case['p_ref']+offset}
    for name in diagnostic.METHODS:
        np.testing.assert_allclose(diagnostic.design(case, name), diagnostic.design(shifted, name), rtol=0, atol=5e-14)
        checks += 1
    for split in ('validation', 'evaluation_reserved'):
        try:
            diagnostic.design(case | {'split': split}, 'boundary_history')
        except AssertionError:
            checks += 1
        else:
            raise AssertionError('held-out case admitted')
    return checks


def compare_metrics(prediction, truth, baseline, reference, weights, norm, record):
    error = prediction-truth
    velocity_error = np.mean(np.sum(np.sum(error[:, :, :3]**2, axis=2)*weights, axis=1))
    velocity_signal = np.mean(np.sum(np.sum(truth[:, :, :3]**2, axis=2)*weights, axis=1))
    pressure_error = np.mean(np.sum(error[:, :, 3]**2*weights, axis=1))
    pressure_signal = np.mean(np.sum((truth[:, :, 3]-reference[:, None])**2*weights, axis=1))
    expected = {'velocity_relative_l2': np.sqrt(velocity_error/velocity_signal),
                'pressure_rmse_declared_pa': np.sqrt(pressure_error),
                'pressure_difference_relative_l2': np.sqrt(pressure_error/pressure_signal),
                'velocity_component_rmse_declared_m_s': np.sqrt(velocity_error/3),
                'normalized_mse': (velocity_error/norm['velocity_scale']**2+pressure_error/norm['pressure_scale']**2)/4,
                'relative_field_error': (3*velocity_error/velocity_signal+pressure_error/pressure_signal)/4}
    for name, value in record.items():
        np.testing.assert_allclose(value, expected[name], rtol=3e-13, atol=1e-13)


def audit(root):
    contract = diagnostic.read(root/'contract.json')
    completion = diagnostic.read(root/'completion.json')
    assert completion['contract_sha256'] == sha(root/'contract.json')
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(root/'sources'/Path(path).name)
    fit = Path(contract['source_fit'])
    for name, expected in contract['source_fit_sha256'].items():
        assert sha(fit/name) == expected
    config = diagnostic.read(fit/'training-config.json')
    norm = diagnostic.read(fit/'normalization.json')
    pipeline.MANIFEST = Path(config['settings']['manifest'])
    manifest = diagnostic.read(pipeline.MANIFEST)
    assert sha(pipeline.MANIFEST) == config['manifest_sha256']
    source = Path(manifest['output_root'])
    assert not list(source.rglob('*0143*'))
    assert sha(source/'native/validation.json') == config['native_admission_sha256']
    items = [item for item in manifest['cases'] if item['split'] == 'train']
    assert [item['case'] for item in items] == contract['cases'] == completion['cases']
    assert not contract['evaluation_assets_loaded'] and not contract['validation_assets_loaded_in_this_run']
    rows = []
    for item in items:
        case = pipeline.load_case(item, source)
        pipeline.geometric_frame(case, source, 'inlet_outlet', True, Path(config['port_features']))
        assert case['source_sha256'] == config['source_sha256'][case['case']]
        regions = diagnostic.training_regions(case, config)
        directory = root/item['case']/'temporal'
        report = diagnostic.read(directory/'diagnostic.json')
        assert sha(directory/'arrays.npz') == report['array_sha256']
        arrays = np.load(directory/'arrays.npz', allow_pickle=False)
        truth = case['truth'][case['frames']]
        target = truth.copy(); target[:, :, 3] -= case['p_base'][case['frames']]
        np.testing.assert_array_equal(arrays['target_residual'], target)
        np.testing.assert_array_equal(arrays['weights'], case['weights'])
        np.testing.assert_array_equal(arrays['pressure_baseline'], case['p_base'][case['frames']])
        np.testing.assert_array_equal(arrays['pressure_reference'], case['p_ref'][case['frames']])
        for name, w in regions.items():
            np.testing.assert_array_equal(arrays['region_'+name], w)
        comparisons = 0
        for method in diagnostic.METHODS:
            x = arrays[method+'_design']; y = target.reshape(len(target), -1)
            # Bind designs to the existing GNN's input channels, independently.
            graph = pipeline.graph(case, norm); static_width = graph['static'].shape[1]
            expected_rows = []
            for i in case['frames']:
                value = pipeline.features(case, graph, i, norm).numpy()[:, static_width:]
                columns = list(value[0, :1 if method == 'inlet_current' else 3].astype(float)*norm['velocity_scale'])
                if method == 'boundary_history':
                    columns += (value[graph['n']+case['outlets'], 3:6].T.astype(float)*norm['pressure_scale']).ravel().tolist()
                expected_rows.append(columns)
            np.testing.assert_allclose(x, expected_rows, rtol=1e-7, atol=2e-5)
            for label in ('resubstitution', 'blocked'):
                prediction = arrays[method+'_'+label]
                expected = np.empty_like(y)
                folds = report['methods'][method]['folds'] if label == 'blocked' else [
                    {'fit_rows': list(range(len(y))), 'query_rows': list(range(len(y)))}]
                coverage = []
                for fold in folds:
                    fit_rows = np.asarray(fold['fit_rows']); query = np.asarray(fold['query_rows'])
                    if label == 'blocked':
                        assert not np.intersect1d(fit_rows, query).size and len(query) == 3
                        assert len(fit_rows) == len(y)-3
                    expected[query] = independent_ridge(x, y, fit_rows, query)
                    coverage.extend(query.tolist())
                assert sorted(coverage) == list(range(len(y)))
                expected = expected.reshape(target.shape); expected[:, :, 3] += arrays['pressure_baseline']
                np.testing.assert_allclose(prediction, expected, rtol=1e-8, atol=1e-8)
                metrics = report['methods'][method][label]
                compare_metrics(prediction, truth, arrays['pressure_baseline'], arrays['pressure_reference'],
                                case['weights'], norm, metrics['global'])
                for name, w in regions.items():
                    compare_metrics(prediction, truth, arrays['pressure_baseline'], arrays['pressure_reference'],
                                    w, norm, metrics['regions'][name])
                comparisons += 1
        # Independent Gram-matrix eigenspectrum vs the original rectangular SVD.
        for name, channels in [('velocity', slice(0, 3)), ('pressure_residual', slice(3, 4))]:
            a = (target[:, :, channels]*np.sqrt(case['weights'])[None, :, None]).reshape(len(target), -1)
            eigenvalues = np.linalg.eigvalsh(a@a.T)[::-1]
            np.testing.assert_allclose(eigenvalues, np.square(report['label_dependent_temporal_rank_oracle'][name]['singular_values']), rtol=1e-7, atol=np.max(eigenvalues)*1e-14)
        specialized = None
        if contract['steps_per_case']:
            path = root/item['case']/'specialization'
            record = diagnostic.read(path/'fit.json')
            assert record['steps'] == contract['steps_per_case'] and record['selection'] == 'fixed final update; no model selection'
            rng = np.random.default_rng(diagnostic.SEED); schedule = []
            while len(schedule) < record['steps']:
                schedule.extend(rng.permutation(case['frames']).tolist())
            assert record['frame_schedule'] == schedule[:record['steps']]
            assert sha(path/'model.json') == record['final_model_sha256']
            case['graph'] = pipeline.graph(case, norm)
            initial = pipeline.load_model_record(diagnostic.read(fit/'model.json'))
            np.testing.assert_array_equal(pipeline.predict(initial, case, norm), np.load(path/'prediction-0000.npz')['prediction'])
            final_record = diagnostic.read(path/'model.json')
            model = pipeline.load_model_record(final_record)
            final = pipeline.predict(model, case, norm)
            np.testing.assert_array_equal(final, np.load(path/f"prediction-{record['steps']:04}.npz")['prediction'])
            for row in record['history']:
                pred = np.load(path/f"prediction-{row['step']:04}.npz")['prediction']
                compare_metrics(pred, truth, arrays['pressure_baseline'], arrays['pressure_reference'], case['weights'], norm, row['metrics']['global'])
                for name, w in regions.items():
                    compare_metrics(pred, truth, arrays['pressure_baseline'], arrays['pressure_reference'], w, norm, row['metrics']['regions'][name])
            # The separate serialized-coefficient interpreter checks one frame.
            g = case['graph']; index = case['frames'][len(case['frames'])//2]
            graph_record = {'schema': SCHEMA, 'nodes': matrix(pipeline.features(case, g, index, norm)),
                            'edge_sets': [{'name': 'mesh_and_boundary', 'edges': g['edges'].tolist(),
                                           'features': matrix(g['attributes'])}]}
            stages = []
            evaluate(final_record, graph_record, lambda name, value: stages.append(value.numpy().copy()))
            with torch.inference_mode():
                expected = model(pipeline.features(case, g, index, norm), g['attributes'], g['index']).numpy()
            np.testing.assert_array_equal(stages[-1], expected)
            specialized = {'before': record['history'][0]['metrics'], 'after': record['history'][-1]['metrics'],
                           'exact_model_replays': 2, 'independent_operator_stages': len(stages)}
        rows.append({'case': case['case'], 'independent_linear_array_comparisons': comparisons,
                     'specialization': specialized,
                     'blocked': {m: report['methods'][m]['blocked'] for m in diagnostic.METHODS}})
    return {'contract_sha256': sha(root/'contract.json'), 'cases': rows,
            'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
            'independent_patient_accuracy': False, 'scientific_acceptance': False}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args()
    torch.set_num_threads(4); torch.use_deterministic_algorithms(True)
    start = time.monotonic()
    checks = analytic_checks()
    report = {} if args.root is None else audit(args.root)
    diagnostic.save(args.output, report | {'analytic_checks': checks, 'script_sha256': sha(__file__),
                                          'wall_seconds': time.monotonic()-start, 'passed': True})
    print(json.dumps({'analytic_checks': checks, 'passed': True, 'wall_seconds': time.monotonic()-start}), flush=True)


if __name__ == '__main__':
    main()
