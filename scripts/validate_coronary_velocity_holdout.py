#!/usr/bin/env python3
"""Independently audit every held-out field metric and the frozen velocity gates."""
import argparse
from pathlib import Path
import time

import numpy as np
import torch

import coronary_response_operator as response
import coronary_velocity_response as velocity
import diagnose_coronary_representation as io
import resume_coronary_velocity as training
import train_coronary_boundary as pipeline
import train_coronary_response as base
import validate_coronary_spatial as independent
from prepare_coronary_reference import sha
from validate_coronary_representation import compare_metrics
from validate_coronary_response import explicit_contraction
from validate_coronary_velocity import reference_kernels


def gates(model, baselines):
    assert baselines
    beats = {k: bool(model[k] < min(v[k] for v in baselines.values())) for k in
             ['velocity_relative_l2', 'pressure_rmse_declared_pa']}
    result = {'beats_all_baselines': all(beats.values()),
              'velocity_relative_l2_below_0_2': bool(model['velocity_relative_l2'] < .2),
              'pressure_difference_relative_l2_below_0_3': bool(model['pressure_difference_relative_l2'] < .3)}
    return result, beats


def audit(root):
    contract = io.read(root/'contract.json')
    selected = io.read(root/'selection.json')
    done = io.read(root/'completion.json')
    assert contract['schema'] == 'hemo-coronary-velocity-resume-v1'
    for name in ['contract', 'normalization', 'model']:
        assert sha(root/(name+'.json')) == selected[name+'_sha256']
    for path, expected in contract['sources_sha256'].items():
        assert sha(path) == expected == sha(root/'sources'/Path(path).name)
    eligible = selected['report']['absolute_gate']['passed'] and selected['numerical_gate_passed']
    assert done['validation_assets_loaded'] == eligible
    assert not done['evaluation_assets_loaded'] and not done['scientific_acceptance']
    result = {'passed': True, 'training_eligible': eligible,
              'model_sha256': selected['model_sha256'], 'validation_assets_loaded': eligible,
              'evaluation_assets_loaded': False, 'scientific_acceptance': False,
              'input_sha256': {str(root/name): sha(root/name) for name in
                               ['contract.json', 'selection.json', 'completion.json', 'model.json', 'normalization.json']}}
    # Check eligibility before any data preparation; closed training gates cannot open a holdout.
    if not eligible:
        assert not list(root.glob('validation*')) and not done['validation_gate_passed']
        return result | {'holdout_checked': False}

    _, config, manifest, source, cases, norm, _, _ = training.prepare(Path(contract['initial']))
    assert norm == io.read(root/'normalization.json') and not list(source.rglob('*0143*'))
    items = [item for item in manifest['cases'] if item['split'] == 'validation']
    assert len(items) == 1 and items[0]['case'] == '0141_H_CORO_KD'
    c = base.load_case(items[0], source, config)
    pipeline.regional.attach(cases+[c], Path(config['regions']), pipeline.MANIFEST, config['native_admission_sha256'])
    graph = response.prepare_graph(c, norm)
    record = io.read(root/'model.json'); model = velocity.load_model(record)
    context = model.context(graph); c['response_graph'] = context
    reference_context, stages = independent.reference_context(record['reference'], graph)
    for key, value in reference_context.items():
        np.testing.assert_allclose(value, context['spatial'][key], rtol=2e-7, atol=2e-7)
    a, b = reference_kernels(record, context)
    actual_kernels = model.kernels(context)
    np.testing.assert_array_equal(a, actual_kernels[0].detach())
    np.testing.assert_array_equal(b, actual_kernels[1].detach())
    prediction = response.predict(model, c, norm)
    raw = explicit_contraction(a.numpy(), b.numpy(), *(v.numpy() for v in response.conditions(c, norm)))
    normalized = prediction.copy(); normalized[:, :, 3] -= c['p_base'][c['frames']]
    normalized /= [norm['velocity_scale']]*3+[norm['pressure_scale']]
    np.testing.assert_allclose(raw, normalized, rtol=3e-5, atol=2e-5)
    baselines, _ = pipeline.baselines(c, cases, norm)
    report = io.read(root/'validation.json')
    assert report['case'] == c['case'] and report['frames'] == c['frames']
    assert report['sampled_interior_nodes'] == len(c['positions'])
    assert report['boundary_traces_supplied'] and not report['interior_field_inputs'] and not report['initial_field_inputs']
    for key in ['circulation_predicted', 'physical_units_verified', 'timestamps_verified', 'independent_patient_accuracy', 'scientific_acceptance']:
        assert not report[key]
    with np.load(root/'validation-predictions.npz', allow_pickle=False) as saved:
        assert set(saved.files) == {'prediction', *baselines}
        np.testing.assert_array_equal(saved['prediction'], prediction)
        for name, value in baselines.items():
            np.testing.assert_array_equal(saved[name], value)
    truth = c['truth'][c['frames']]
    args = (truth, c['p_base'][c['frames']], c['p_ref'][c['frames']])
    metric_records = 0

    def check_metrics(weights, measured, references):
        nonlocal metric_records
        assert set(references) == set(baselines)
        compare_metrics(prediction, *args, weights, norm, measured); metric_records += 1
        for name, value in baselines.items():
            compare_metrics(value, *args, weights, norm, references[name]); metric_records += 1
        return gates(measured, references)

    global_gates, beats = check_metrics(c['weights'], report['model'], report['baselines'])
    assert report['validation_gates'] == global_gates and report['beats_each_metric'] == beats
    global_passed = all(global_gates.values())
    assert report['global_conditional_reconstruction_gate_passed'] == global_passed
    region_passed = []
    for region, row in zip(c['regions'], report['regional_validation'], strict=True):
        assert region['name'] == row['name'] and region['selection_sha256'] == row['selection_sha256']
        values, _ = check_metrics(region['weights'], row['model'], row['baselines'])
        assert row['gates'] == values
        region_passed.append(all(values.values()))
    assert region_passed and report['regional_gate_passed'] == all(region_passed)
    accepted = global_passed and all(region_passed)
    assert done['validation_gate_passed'] == report['conditional_reconstruction_gate_passed'] == accepted
    score = .5*report['model']['normalized_mse']+.5*np.mean([r['model']['relative_field_error'] for r in report['regional_validation']])
    np.testing.assert_allclose(score, report['regional_selection_score'], rtol=3e-13, atol=1e-13)
    assert not list(source.rglob('*0143*'))
    result['input_sha256'].update({str(root/name): sha(root/name) for name in ['validation.json', 'validation-predictions.npz']})
    return result | {'holdout_checked': True, 'case': c['case'], 'frames': len(c['frames']),
                     'metric_records': metric_records, 'baseline_names': sorted(baselines),
                     'independent_geometry_stages': stages,
                     'maximum_normalized_contraction_error': float(np.abs(raw-normalized).max()),
                     'global_gates': global_gates, 'regional_gates_passed': region_passed,
                     'validation_gate_passed': accepted, 'validation': report}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=False)
    start = time.monotonic(); torch.set_num_threads(4); torch.use_deterministic_algorithms(True)
    result = audit(args.root)
    result.update(wall_seconds=time.monotonic()-start, auditor_sha256=sha(__file__))
    io.save(args.output/'checks.json', result)
    print({k: v for k, v in result.items() if k not in ['validation', 'input_sha256', 'independent_geometry_stages']}, flush=True)


if __name__ == '__main__':
    main()
