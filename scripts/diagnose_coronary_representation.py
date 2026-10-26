#!/usr/bin/env python3
"""Training-only boundary identifiability and per-anatomy fitting diagnostics.

Case-specific linear response coefficients and specialized neural weights use
interior labels. They are diagnostic oracles, never transferable inference
models. No validation/evaluation case is loaded and no candidate is selected.
"""
import argparse
import json
import math
from pathlib import Path
import shutil
import time

import numpy as np
import torch

import train_coronary_boundary as pipeline
from prepare_coronary_reference import sha

RIDGE = 1e-3
BLOCK = 3
SEED = 20261026
METHODS = ('inlet_current', 'inlet_history', 'boundary_history')


def read(path):
    return json.loads(Path(path).read_text())


def save(path, value):
    with Path(path).open('x') as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write('\n')


def design(case, method):
    """Only the same three-step boundary observations as the existing GNN."""
    assert method in METHODS and case['split'] == 'train'
    indices = np.asarray(case['frames'])
    history = np.column_stack([case['speed'][indices-lag] for lag in range(3)])
    if method == 'inlet_current':
        return history[:, :1]
    if method == 'inlet_history':
        return history
    pressure = np.concatenate([
        case['outlet_pressure'][indices-lag] - case['p_ref'][indices-lag, None]
        for lag in range(3)], axis=1)
    return np.column_stack([history, pressure])


def ridge_predict(x, y, fit, query, penalty=RIDGE):
    """Fold-local predictor scaling, unpenalized intercept, stable SVD solve."""
    assert x.ndim == 2 and y.ndim == 2 and len(x) == len(y)
    assert np.isfinite(x).all() and np.isfinite(y).all() and penalty > 0
    fit, query = np.asarray(fit), np.asarray(query)
    assert len(fit) >= 2 and len(np.unique(fit)) == len(fit)
    assert np.all((fit >= 0) & (fit < len(x)))
    assert np.all((query >= 0) & (query < len(x)))
    mean = x[fit].mean(axis=0)
    std = x[fit].std(axis=0)
    active = std > 1e-12 * np.maximum(1., np.max(np.abs(x[fit]), axis=0))
    scale = np.where(active, std, 1.)
    a = (x[fit] - mean) / scale * active
    center = y[fit].mean(axis=0)
    u, s, vt = np.linalg.svd(a, full_matrices=False)
    weights = (vt.T * (s / (s*s + penalty*len(fit)))) @ (u.T @ (y[fit] - center))
    result = ((x[query] - mean) / scale * active) @ weights + center
    assert np.isfinite(result).all()
    return result, {'mean': mean, 'scale': scale, 'active': active,
                    'weights': weights, 'center': center, 'singular_values': s}


def blocked_predictions(x, y):
    indices = np.arange(len(x))
    assert len(x) >= 2*BLOCK and len(x) % BLOCK == 0
    predictions = np.empty_like(y)
    folds = []
    for offset in range(0, len(x), BLOCK):
        query = indices[offset:offset+BLOCK]
        fit = np.setdiff1d(indices, query)
        assert not np.intersect1d(fit, query).size
        predictions[query], parameters = ridge_predict(x, y, fit, query)
        folds.append((fit, query, parameters))
    return predictions, folds


def field_metrics(prediction, case, norm, region_weights):
    result = {'global': pipeline.metrics(prediction, case, norm), 'regions': {}}
    for name, weights in region_weights.items():
        result['regions'][name] = pipeline.regional.metrics(prediction, case, weights)
    return result


def training_regions(case, config):
    """Load only selections for this training case; bind archived loss weights."""
    assert case['split'] == 'train'
    record = read(Path(config['regions']) / 'preparation.json')
    assert sha(Path(config['regions']) / 'preparation.json') == config['regional_inputs']['preparation_sha256']
    row = next(r for r in record['cases'] if r['case'] == case['case'])
    assert row['split'] == 'train'
    regions = []
    for r in row['regions']:
        path = Path(r['directory']) / 'selection.npz'
        assert sha(path) == r['selection_sha256'] == config['regional_inputs']['selections_sha256'][case['case']][r['source_label']]
        with np.load(path, allow_pickle=False) as values:
            np.testing.assert_array_equal(values['sampled_node_indices'], case['geometry']['volume_node_ids'])
            weights = values['sampled_nodal_volume_source_cubed'].copy()
        assert np.isfinite(weights).all() and np.all(weights >= 0) and weights.sum() > 0
        regions.append({'name': r['source_label'], 'weights': weights / weights.sum(),
                        'selection_sha256': r['selection_sha256']})
    case['regions'] = regions
    return {r['name']: r['weights'] for r in regions}


def diagnostics(case, norm, region_weights, output):
    output.mkdir()
    target = case['truth'][case['frames']].copy()
    target[:, :, 3] -= case['p_base'][case['frames']]
    y = target.reshape(len(target), -1)
    arrays = {'target_residual': target, 'weights': case['weights'],
              'pressure_baseline': case['p_base'][case['frames']],
              'pressure_reference': case['p_ref'][case['frames']]}
    arrays.update({'region_'+name: w for name, w in region_weights.items()})
    methods = {}
    for method in METHODS:
        x = design(case, method)
        indices = np.arange(len(x))
        fitted, parameters = ridge_predict(x, y, indices, indices)
        blocked, folds = blocked_predictions(x, y)
        arrays[method+'_design'] = x
        rows = []
        for label, result in [('resubstitution', fitted), ('blocked', blocked)]:
            prediction = result.reshape(target.shape).copy()
            prediction[:, :, 3] += case['p_base'][case['frames']]
            arrays[method+'_'+label] = prediction
            rows.append(field_metrics(prediction, case, norm, region_weights))
        for key, value in parameters.items():
            arrays[method+'_full_'+key] = value
        fold_rows = []
        for index, (fit, query, params) in enumerate(folds):
            for key, value in params.items():
                arrays[f'{method}_fold{index}_{key}'] = value
            fold_rows.append({'fit_rows': fit.tolist(), 'query_rows': query.tolist(),
                              'fit_frames': np.asarray(case['frames'])[fit].tolist(),
                              'query_frames': np.asarray(case['frames'])[query].tolist()})
        methods[method] = {'features': x.shape[1], 'resubstitution': rows[0], 'blocked': rows[1],
                           'folds': fold_rows}
    pod = {}
    for name, channels in [('velocity', slice(0, 3)), ('pressure_residual', slice(3, 4))]:
        weighted = (target[:, :, channels]*np.sqrt(case['weights'])[None, :, None]).reshape(len(target), -1)
        singular = np.linalg.svd(weighted, compute_uv=False)
        assert np.sum(singular**2) > 0
        pod[name] = {'singular_values': singular.tolist(), 'relative_tail_l2': {
            str(rank): float(np.sqrt(np.sum(singular[rank:]**2) / np.sum(singular**2)))
            for rank in (1, 3, 6)}}
    np.savez_compressed(output/'arrays.npz', **arrays)
    report = {'case': case['case'], 'split': case['split'], 'frames': case['frames'],
              'ridge_penalty': RIDGE, 'held_out_contiguous_frames_per_fold': BLOCK,
              'methods': methods, 'label_dependent_temporal_rank_oracle': pod,
              'array_sha256': sha(output/'arrays.npz'), 'same_anatomy_same_cycle': True,
              'target_fitted_spatial_coefficients': True, 'transfer_model': False,
              'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
              'scientific_acceptance': False}
    save(output/'diagnostic.json', report)
    print(json.dumps({'event': 'temporal_diagnostic', 'case': case['case'], 'blocked': {
        name: values['blocked']['global'] for name, values in methods.items()}}), flush=True)


def specialize(case, norm, region_weights, initial, loss_weight, steps, output):
    """Fixed-duration per-case fit, same architecture/inputs/regional objective."""
    output.mkdir()
    torch.manual_seed(SEED)
    rng = np.random.default_rng(SEED)
    model = pipeline.load_model_record(initial)
    g = case['graph'] = pipeline.graph(case, norm)
    features = {i: pipeline.features(case, g, i, norm) for i in case['frames']}
    scales = np.array([norm['velocity_scale']]*3 + [norm['pressure_scale']])
    targets = {}
    for i in case['frames']:
        target = case['truth'][i].copy()
        target[:, 3] -= case['p_base'][i]
        targets[i] = torch.from_numpy((target/scales).astype(np.float32))
    weight = torch.from_numpy(loss_weight)
    optimizer = torch.optim.Adam(model.parameters(), lr=.0003)
    start = time.monotonic()
    history = []
    def assess(step):
        prediction = pipeline.predict(model, case, norm)
        metrics = field_metrics(prediction, case, norm, region_weights)
        row = {'step': step, 'metrics': metrics, 'wall_seconds': time.monotonic()-start}
        history.append(row)
        np.savez_compressed(output/f'prediction-{step:04}.npz', prediction=prediction)
        print(json.dumps({'event': 'specialization', 'case': case['case'], **row}), flush=True)
    assess(0)
    schedule = []
    while len(schedule) < steps:
        schedule.extend(rng.permutation(case['frames']).tolist())
    schedule = schedule[:steps]
    for step, index in enumerate(schedule, 1):
        model.train()
        optimizer.zero_grad(set_to_none=True)
        prediction = model(features[index], g['attributes'], g['index'])[:g['n']]
        loss = ((prediction-targets[index]).square()*weight).sum()/4
        assert torch.isfinite(loss)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1., error_if_nonfinite=True)
        optimizer.step()
        lr = .0003*(.1+.9*.5*(1+math.cos(math.pi*step/steps)))
        for group in optimizer.param_groups:
            group['lr'] = lr
        if step % 200 == 0 or step == steps:
            assess(step)
    record = model.export()
    save(output/'model.json', record)
    restored = pipeline.load_model_record(record)
    np.testing.assert_array_equal(pipeline.predict(restored, case, norm),
                                  np.load(output/f'prediction-{steps:04}.npz')['prediction'])
    save(output/'fit.json', {'case': case['case'], 'steps': steps, 'history': history,
         'frame_schedule': schedule, 'final_model_sha256': sha(output/'model.json'),
         'parameters': sum(p.numel() for p in model.parameters()), 'seed': SEED,
         'initial_learning_rate': .0003, 'scheduler': 'cosine to one tenth',
         'selection': 'fixed final update; no model selection',
         'objective': 'unchanged archived half global, half regional weights',
         'model_roundtrip_exact': True, 'validation_assets_loaded': False,
         'evaluation_assets_loaded': False, 'transfer_model': False, 'scientific_acceptance': False})


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--source-fit', type=Path, default=Path('data/coronary-region-objective-validation/fit'))
    parser.add_argument('--output', type=Path, required=True)
    parser.add_argument('--steps', type=int, default=600)
    args = parser.parse_args()
    assert 0 <= args.steps <= 2000
    args.output.mkdir(parents=True, exist_ok=False)
    started = time.time_ns()
    torch.set_num_threads(4)
    torch.use_deterministic_algorithms(True)
    config = read(args.source_fit/'training-config.json')
    selection = read(args.source_fit/'selection.json')
    norm = read(args.source_fit/'normalization.json')
    initial = read(args.source_fit/'model.json')
    for name, key in [('model.json', 'model_sha256'), ('normalization.json', 'normalization_sha256'),
                      ('training-config.json', 'config_sha256')]:
        assert sha(args.source_fit/name) == selection[key]
    assert norm['pressure_gauge_mode'] == 'time_dependent_offset_invariant'
    pipeline.MANIFEST = Path(config['settings']['manifest'])
    manifest = read(pipeline.MANIFEST)
    assert sha(pipeline.MANIFEST) == config['manifest_sha256']
    root = Path(manifest['output_root'])
    assert sha(root/'native/validation.json') == config['native_admission_sha256']
    assert not list(root.rglob('*0143*'))
    assert config.get('boundary_context', {}).get('mode', 'send_only') == 'send_only'
    items = [item for item in manifest['cases'] if item['split'] == 'train']
    assert [item['case'] for item in items] == config['training_cases'] == norm['fit_cases']
    source_paths = [Path(__file__), Path(pipeline.__file__)] + [Path('scripts')/name for name in pipeline.DEPENDENCIES]
    sources = {str(p): sha(p) for p in source_paths}
    frozen = args.output/'sources'
    frozen.mkdir()
    for path in source_paths:
        shutil.copyfile(path, frozen/path.name)
    bindings = {name: sha(args.source_fit/name) for name in
                ['model.json', 'normalization.json', 'training-config.json', 'selection.json', 'loss-weights.npz']}
    assert bindings['loss-weights.npz'] == config['regional_objective_sha256']['loss-weights.npz']
    # Freeze experiment settings before opening any training-case targets.
    save(args.output/'contract.json', {'schema': 'hemo-coronary-representation-diagnostic-v1',
        'created_unix_ns': started, 'source_fit': str(args.source_fit), 'source_fit_sha256': bindings,
        'sources_sha256': sources, 'cases': [item['case'] for item in items],
        'steps_per_case': args.steps, 'ridge_penalty': RIDGE, 'blocked_frames': BLOCK,
        'scope': 'training-case oracle and fixed-duration capacity diagnostics; no transferable candidate',
        'initial_checkpoint_previously_selected_using_validation': True,
        'validation_assets_loaded_in_this_run': False, 'evaluation_assets_loaded': False,
        'physical_units_verified': False, 'timestamps_verified': False, 'scientific_acceptance': False})
    weights = np.load(args.source_fit/'loss-weights.npz', allow_pickle=False)
    for item in items:
        case = pipeline.load_case(item, root)
        pipeline.geometric_frame(case, root, 'inlet_outlet', True, Path(config['port_features']))
        assert case['source_sha256'] == config['source_sha256'][case['case']]
        regions = training_regions(case, config)
        expected, _ = pipeline.regional.training_weights(case, norm)
        np.testing.assert_array_equal(expected, weights[case['case']])
        case_output = args.output/case['case']
        case_output.mkdir()
        diagnostics(case, norm, regions, case_output/'temporal')
        if args.steps:
            specialize(case, norm, regions, initial, expected, args.steps, case_output/'specialization')
    assert sources == {str(p): sha(p) for p in source_paths}, 'sources changed during diagnostic'
    assert bindings == {name: sha(args.source_fit/name) for name in bindings}
    save(args.output/'completion.json', {'finished_unix_ns': time.time_ns(),
         'contract_sha256': sha(args.output/'contract.json'), 'sources_unchanged': True,
         'source_fit_unchanged': True, 'cases': [item['case'] for item in items],
         'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
         'scientific_acceptance': False})


if __name__ == '__main__':
    main()
