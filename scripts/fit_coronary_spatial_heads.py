#!/usr/bin/env python3
"""Fit final affine spatial residual heads with the entire additive base frozen."""
import argparse
import json
from pathlib import Path
import platform
import shutil
import time

import numpy as np
import torch

import coronary_spatial_heads as linear
import coronary_spatial_response as spatial
import coronary_regional_weights as gates
import coronary_response_operator as response
import diagnose_coronary_representation as io
import refine_coronary_spatial as preparation
import train_coronary_boundary as pipeline
import train_coronary_response as base
from prepare_coronary_reference import sha

CUTOFFS = [1e-2, 1e-3, 1e-4, 1e-5, 1e-6]
ADDED = ['coronary_spatial_heads.py', 'fit_coronary_spatial_heads.py', 'validate_coronary_spatial_heads.py']
INITIAL = Path('data/coronary-spatial-refinement-validation/fit')


def binding():
    contract = io.read(INITIAL/'contract.json'); selected = io.read(INITIAL/'selection.json')
    for name in ['contract', 'normalization', 'model']:
        assert sha(INITIAL/(name+'.json')) == selected[name+'_sha256']
    done = io.read(INITIAL/'completion.json')
    assert done['sources_unchanged'] and done['base_models_unchanged']
    for mode in spatial.MODES:
        assert sha(INITIAL/mode/'model.json') == selected['endpoints'][mode]['model_sha256']
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(INITIAL/'sources'/Path(path).name)
    paths = ['contract.json', 'selection.json', 'completion.json', 'normalization.json', 'model.json']
    paths += [m+'/model.json' for m in spatial.MODES]
    return contract, selected, {p: sha(INITIAL/p) for p in paths}


def prepare():
    contract, selected, frozen = binding()
    _, previous, config, manifest, source, cases, norm, old_models = preparation.prepare()
    assert previous == contract['initial_sha256'] and norm == io.read(INITIAL/'normalization.json')
    models = {m: spatial.load_model(io.read(INITIAL/m/'model.json')) for m in spatial.MODES}
    assert all(models[m].base.export() == old_models[m].base.export() for m in spatial.MODES)
    return selected, frozen, config, manifest, source, cases, norm, models


def target(case, norm):
    result = case['truth'][case['frames']].copy()
    result[:, :, 3] -= case['p_base'][case['frames']]
    return result/np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])


def assess(model, cases, norm, caches, contexts, directory):
    for case in cases: case['response_graph'] = contexts[case['case']]
    directory.mkdir()
    io.save(directory/'model.json', model.export())
    row = base.assess_training(model, cases, norm, directory, 0)
    row['model_sha256'] = sha(directory/'model.json')
    row['absolute_gate'] = gates.absolute_gate(row['cases'])
    coefficient = linear.coefficients(model); parity = []
    with np.load(directory/'prediction-0000.npz') as predictions:
        for case in cases:
            f, p = caches[case['case']]; q, boundary = (x.numpy() for x in case['response_conditions'])
            mathematical = linear.base_field(contexts[case['case']], q, boundary)+np.stack([linear.design(f, p, a, b) @ coefficient for a,b in zip(q, boundary, strict=True)])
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
    old, _, initial = binding()
    sources = dict(old['sources_sha256'])
    assert all(sha(p) == h for p,h in sources.items())
    for name in ADDED: sources['scripts/'+name] = sha('scripts/'+name)
    frozen = args.output/'sources'; frozen.mkdir()
    for path in sources: shutil.copyfile(path, frozen/Path(path).name)
    contract = {'schema': 'hemo-coronary-spatial-head-fit-v1', 'created_unix_ns': time.time_ns(),
        'initial': str(INITIAL), 'initial_sha256': initial, 'sources_sha256': sources,
        'arms': spatial.MODES, 'cutoffs': CUTOFFS,
        'objective': 'unchanged equal-case, ordinary global/regional normalized field objective; float64 reference targets, original float32 spatial weights',
        'fit': 'streaming QR of weighted [design, target-minus-frozen-base-minus-original-linear-residual], column scaling, truncated SVD minimum scaled-norm coefficient increment',
        'scale_floor_fraction': 1e-6, 'frozen': 'entire original base model, geometry contexts and both residual decoder nonlinear prefixes',
        'selection': 'minimum ordinary training score among numerical and absolute-gate passing candidates; if none, numerical-passing minimum for rejected diagnostic only; initial included',
        'numerical_gate': {'rtol': 3e-5, 'atol': 2e-5, 'scope': 'float32 exported model versus float64 linear realization on all training frames'},
        'validation_policy': 'one frozen selected candidate only after every global/regional training gate passes; unchanged validation gates',
        'python': platform.python_version(), 'numpy': np.__version__, 'torch': torch.__version__,
        'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
        'physical_units_verified': False, 'timestamps_verified': False, 'scientific_acceptance': False}
    io.save(args.output/'contract.json', contract)
    original, actual_binding, config, manifest, source, cases, norm, models = prepare()
    assert actual_binding == initial
    io.save(args.output/'normalization.json', norm)
    graphs = {c['case']: c['response_graph'] for c in cases}
    reports = {}; factor_hashes = {}
    for mode, model in models.items():
        directory = args.output/mode; directory.mkdir(); (directory/'features').mkdir()
        original_record = model.export(); original_coefficient = linear.coefficients(model)
        contexts = {c['case']: model.context(graphs[c['case']]) for c in cases}
        caches = {}; metadata = []
        for case in cases:
            context = contexts[case['case']]
            caches[case['case']] = linear.features(model, context)
            path = directory/'features'/(case['case']+'.npz')
            np.savez_compressed(path, flow_features=caches[case['case']][0], pressure_features=caches[case['case']][1],
                                flow=case['response_conditions'][0].numpy(), pressure=case['response_conditions'][1].numpy(),
                                flow_base=context['flow_base'].numpy(), pressure_base=context['pressure_base'].numpy())
            metadata.append({'case': case['case'], 'features_sha256': sha(path), 'base_fingerprint': context['base_fingerprint']})
        io.save(directory/'features.json', metadata)
        initial_name = mode+'/initial'
        reports[initial_name] = assess(model, cases, norm, caches, contexts, directory/'initial')
        assert reports[initial_name]['numerical_gate_passed']
        assert reports[initial_name]['cases'] == original['endpoints'][mode]['report']['cases']
        with np.load(directory/'initial/prediction-0000.npz') as a, np.load(INITIAL/mode/f"prediction-{original['selected_step']:04}.npz") as b:
            for case in cases: np.testing.assert_array_equal(a[case['case']], b[case['case']])
        columns = len(original_coefficient)
        velocity = linear.Factor(columns, 3); pressure = linear.Factor(columns, 1)
        for case in cases:
            f, p = caches[case['case']]; q, boundary = (x.numpy() for x in case['response_conditions'])
            truth = target(case, norm); fixed = linear.base_field(contexts[case['case']], q, boundary)
            w = case['loss_weight'].numpy().astype(float)/(4*len(cases)*len(q))
            np.testing.assert_array_equal(w[:, :3], np.repeat(w[:, :1], 3, axis=1))
            for index in range(len(q)):
                design = linear.design(f, p, q[index], boundary[index])
                residual = truth[index]-fixed[index]-design @ original_coefficient
                velocity.add(design, residual[:, :3], w[:, 0], case['split'])
                pressure.add(design, residual[:, 3:], w[:, 3], case['split'])
            print(json.dumps({'arm': mode, 'factor_case': case['case'], 'rows': velocity.rows, 'seconds': time.monotonic()-started}), flush=True)
        path = directory/'factors.npz'
        np.savez_compressed(path, velocity=velocity.r, pressure=pressure.r, original_coefficients=original_coefficient)
        factor_hashes[mode] = sha(path)
        for cutoff in CUTOFFS:
            name = f'rcond-{cutoff:.0e}'; key = mode+'/'+name
            v, vr = velocity.solve(cutoff); p, pr = pressure.solve(cutoff)
            values = original_coefficient+np.column_stack([v, p])
            linear.install(model, values)
            assert linear.frozen_record(model.export()) == linear.frozen_record(original_record)
            reports[key] = assess(model, cases, norm, caches, contexts, directory/name)
            np.savez_compressed(directory/name/'solve.npz', requested_coefficients=values,
                                exported_coefficients=linear.coefficients(model))
            io.save(directory/name/'solve.json', {'velocity': vr, 'pressure': pr})
            print(json.dumps({'candidate': key, 'score': reports[key]['training_score'],
                             'absolute_gate': reports[key]['absolute_gate'], 'numerical': reports[key]['numerical_gate_passed']}), flush=True)
    eligible = [n for n,r in reports.items() if r['numerical_gate_passed'] and r['absolute_gate']['passed']]
    if not eligible: eligible = [n for n,r in reports.items() if r['numerical_gate_passed']]
    chosen = min(eligible, key=lambda n: (reports[n]['training_score'], n))
    shutil.copyfile(args.output/chosen/'model.json', args.output/'model.json')
    selection = {'created_unix_ns': time.time_ns(), 'selected': chosen, 'reports': reports,
        'model_sha256': sha(args.output/'model.json'), 'normalization_sha256': sha(args.output/'normalization.json'),
        'contract_sha256': sha(args.output/'contract.json'), 'factors_sha256': factor_hashes,
        'validation_assets_loaded': False, 'evaluation_assets_loaded': False, 'scientific_acceptance': False}
    io.save(args.output/'selection.json', selection)
    validation = None
    if reports[chosen]['absolute_gate']['passed']:
        model = spatial.load_model(io.read(args.output/'model.json'))
        case = base.load_case(next(x for x in manifest['cases'] if x['split'] == 'validation'), source, config)
        pipeline.regional.attach(cases+[case], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
        case['response_graph'] = model.context(response.prepare_graph(case, norm))
        prediction = response.predict(model, case, norm); baseline, _ = pipeline.baselines(case, cases, norm)
        validation = pipeline.assess(prediction, case, norm, baseline)
        np.savez_compressed(args.output/'validation-predictions.npz', prediction=prediction, **baseline)
        io.save(args.output/'validation.json', validation)
    assert sources == {p: sha(p) for p in sources} and initial == binding()[2]
    assert not list(source.rglob('*0143*'))
    io.save(args.output/'completion.json', {'finished_unix_ns': time.time_ns(), 'selected': chosen,
        'sources_unchanged': True, 'initial_unchanged': True, 'validation_assets_loaded': validation is not None,
        'validation_gate_passed': validation is not None and validation['conditional_reconstruction_gate_passed'],
        'evaluation_assets_loaded': False, 'scientific_acceptance': False, 'wall_seconds': time.monotonic()-started})


if __name__ == '__main__': main()
