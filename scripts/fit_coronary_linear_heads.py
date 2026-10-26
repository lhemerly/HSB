#!/usr/bin/env python3
"""Fit final affine response heads on training fields with all features frozen."""
import argparse
import json
from pathlib import Path
import platform
import shutil
import time

import numpy as np
import torch

import coronary_linear_heads as linear
import coronary_regional_weights as gates
import coronary_response_operator as response
import diagnose_coronary_representation as io
import finetune_coronary_regions as preparation
import train_coronary_boundary as pipeline
import train_coronary_response as base
from train_coronary_temporal import CONTROL, control_binding
from prepare_coronary_reference import sha

CUTOFFS = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
ADDED = ['coronary_linear_heads.py', 'fit_coronary_linear_heads.py', 'validate_coronary_linear_heads.py']


def prepare():
    old, selection, binding = control_binding()
    _, _, initial, config, manifest, root, cases, norm = preparation.prepare(preparation.INITIAL)
    assert initial == old['initial_sha256']
    model = response.load_model(io.read(CONTROL/'control/model.json'))
    with np.load(CONTROL/'control/loss-weights.npz') as saved:
        for case in cases: np.testing.assert_array_equal(case['loss_weight'], saved[case['case']])
    return selection, binding, config, manifest, root, cases, norm, model


def target(case, norm):
    result = case['truth'][case['frames']].copy()
    result[:, :, 3] -= case['p_base'][case['frames']]
    return result/np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])


def assess(model, cases, norm, caches, directory):
    directory.mkdir()
    io.save(directory/'model.json', model.export())
    row = base.assess_training(model, cases, norm, directory, 0)
    row['model_sha256'] = sha(directory/'model.json')
    row['absolute_gate'] = gates.absolute_gate(row['cases'])
    coefficient = linear.coefficients(model); parity = []
    with np.load(directory/'prediction-0000.npz') as predictions:
        for case in cases:
            f, p = caches[case['case']]; q, boundary = (x.numpy() for x in case['response_conditions'])
            mathematical = np.stack([linear.design(f, p, a, b) @ coefficient for a,b in zip(q, boundary, strict=True)])
            actual = predictions[case['case']].copy(); actual[:, :, 3] -= case['p_base'][case['frames']]
            actual /= [norm['velocity_scale']]*3+[norm['pressure_scale']]
            parity.append({'case': case['case'], 'maximum_normalized_realization_error': float(np.max(np.abs(actual-mathematical))),
                           'passed': bool(np.allclose(actual, mathematical, rtol=3e-5, atol=2e-5))})
    row['linear_realization'] = parity; row['numerical_gate_passed'] = all(x['passed'] for x in parity)
    io.save(directory/'report.json', row)
    return row


def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=False)
    started = time.monotonic(); torch.set_num_threads(4); torch.use_deterministic_algorithms(True)
    old, _, binding = control_binding()
    source_snapshot = Path('data/coronary-temporal-validation/fit/contract.json')
    sources = dict(io.read(source_snapshot)['sources_sha256'])
    assert all(sha(p) == h for p,h in sources.items())
    for name in ADDED: sources['scripts/'+name] = sha('scripts/'+name)
    frozen = args.output/'sources'; frozen.mkdir()
    for path in sources: shutil.copyfile(path, frozen/Path(path).name)
    contract = {'schema': 'hemo-coronary-linear-head-fit-v1', 'created_unix_ns': time.time_ns(),
        'control': str(CONTROL), 'control_sha256': binding, 'sources_sha256': sources,
        'source_snapshot': str(source_snapshot), 'source_snapshot_sha256': sha(source_snapshot),
        'cutoffs': CUTOFFS, 'initial_model_sha256': sha(CONTROL/'control/model.json'),
        'objective': 'unchanged equal-case, ordinary global/regional normalized field objective; float64 reference targets, original float32 spatial weights',
        'fit': 'streaming QR of weighted [design, target-minus-original-linear-prediction], column scaling, truncated SVD minimum scaled-norm coefficient increment',
        'scale_floor_fraction': 1e-6, 'frozen': 'geometry encoder and both decoder nonlinear prefixes',
        'selection': 'minimum ordinary training score among numerical and absolute-gate passing candidates; if none, numerical-passing minimum for rejected diagnostic only; initial included',
        'numerical_gate': {'rtol': 3e-5, 'atol': 2e-5, 'scope': 'float32 exported model versus float64 linear realization on all training frames'},
        'validation_policy': 'one frozen selected candidate only after every global/regional training gate passes; unchanged validation gates',
        'python': platform.python_version(), 'numpy': np.__version__, 'torch': torch.__version__,
        'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
        'physical_units_verified': False, 'timestamps_verified': False, 'scientific_acceptance': False}
    io.save(args.output/'contract.json', contract)
    original, actual_binding, config, manifest, root, cases, norm, model = prepare(); assert actual_binding == binding
    io.save(args.output/'normalization.json', norm)
    original_record = model.export(); original_coefficient = linear.coefficients(model)
    caches = {}; metadata = []; (args.output/'features').mkdir()
    for case in cases:
        caches[case['case']] = linear.features(model, case['response_graph'])
        path = args.output/'features'/(case['case']+'.npz')
        np.savez_compressed(path, flow_features=caches[case['case']][0], pressure_features=caches[case['case']][1],
                            flow=case['response_conditions'][0].numpy(), pressure=case['response_conditions'][1].numpy())
        metadata.append({'case': case['case'], 'features_sha256': sha(path)})
    io.save(args.output/'features.json', metadata)
    reports = {'initial': assess(model, cases, norm, caches, args.output/'initial')}
    assert reports['initial']['numerical_gate_passed']
    assert reports['initial']['cases'] == original['endpoints']['control']['report']['cases']
    with np.load(args.output/'initial/prediction-0000.npz') as a, np.load(CONTROL/'control/prediction-2000.npz') as b:
        for case in cases: np.testing.assert_array_equal(a[case['case']], b[case['case']])
    columns = len(original_coefficient); velocity = linear.Factor(columns, 3); pressure = linear.Factor(columns, 1)
    for case in cases:
        f, p = caches[case['case']]; q, boundary = (x.numpy() for x in case['response_conditions'])
        truth = target(case, norm); w = case['loss_weight'].numpy().astype(float)/(4*len(cases)*len(q))
        np.testing.assert_array_equal(w[:, :3], np.repeat(w[:, :1], 3, axis=1))
        for index in range(len(q)):
            design = linear.design(f, p, q[index], boundary[index])
            residual = truth[index]-design @ original_coefficient
            velocity.add(design, residual[:, :3], w[:, 0], case['split'])
            pressure.add(design, residual[:, 3:], w[:, 3], case['split'])
        print(json.dumps({'factor_case': case['case'], 'rows': velocity.rows, 'seconds': time.monotonic()-started}), flush=True)
    np.savez_compressed(args.output/'factors.npz', velocity=velocity.r, pressure=pressure.r, original_coefficients=original_coefficient)
    solves = {}
    for cutoff in CUTOFFS:
        name = f'rcond-{cutoff:.0e}'
        v, vr = velocity.solve(cutoff); p, pr = pressure.solve(cutoff)
        values = original_coefficient+np.column_stack([v, p])
        linear.install(model, values); assert linear.frozen_record(model.export()) == linear.frozen_record(original_record)
        reports[name] = assess(model, cases, norm, caches, args.output/name)
        np.savez_compressed(args.output/name/'solve.npz', requested_coefficients=values,
                            exported_coefficients=linear.coefficients(model))
        solves[name] = {'velocity': vr, 'pressure': pr}
        io.save(args.output/name/'solve.json', solves[name])
        print(json.dumps({'candidate': name, 'score': reports[name]['training_score'],
                         'absolute_gate': reports[name]['absolute_gate'], 'numerical': reports[name]['numerical_gate_passed']}), flush=True)
    eligible = [n for n,r in reports.items() if r['numerical_gate_passed'] and r['absolute_gate']['passed']]
    if not eligible: eligible = [n for n,r in reports.items() if r['numerical_gate_passed']]
    chosen = min(eligible, key=lambda n: (reports[n]['training_score'], n))
    shutil.copyfile(args.output/chosen/'model.json', args.output/'model.json')
    selection = {'created_unix_ns': time.time_ns(), 'selected': chosen, 'reports': reports,
        'model_sha256': sha(args.output/'model.json'), 'normalization_sha256': sha(args.output/'normalization.json'),
        'contract_sha256': sha(args.output/'contract.json'), 'factors_sha256': sha(args.output/'factors.npz'),
        'validation_assets_loaded': False, 'evaluation_assets_loaded': False, 'scientific_acceptance': False}
    io.save(args.output/'selection.json', selection)
    validation = None
    if reports[chosen]['absolute_gate']['passed']:
        model = response.load_model(io.read(args.output/'model.json'))
        case = base.load_case(next(x for x in manifest['cases'] if x['split'] == 'validation'), root, config)
        pipeline.regional.attach(cases+[case], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        case['response_graph'] = response.prepare_graph(case, norm)
        prediction = response.predict(model, case, norm); baseline, _ = pipeline.baselines(case, cases, norm)
        validation = pipeline.assess(prediction, case, norm, baseline)
        np.savez_compressed(args.output/'validation-predictions.npz', prediction=prediction, **baseline)
        io.save(args.output/'validation.json', validation)
    assert sources == {p: sha(p) for p in sources} and binding == control_binding()[2]
    assert not list(root.rglob('*0143*'))
    io.save(args.output/'completion.json', {'finished_unix_ns': time.time_ns(), 'selected': chosen,
        'sources_unchanged': True, 'control_unchanged': True, 'validation_assets_loaded': validation is not None,
        'validation_gate_passed': validation is not None and validation['conditional_reconstruction_gate_passed'],
        'evaluation_assets_loaded': False, 'scientific_acceptance': False, 'wall_seconds': time.monotonic()-started})


if __name__ == '__main__': main()
