#!/usr/bin/env python3
"""Frozen training-only cohort adapter for legacy and native-feature case packages.

This prepares inputs/losses for existing response models. It never loads a
validation/evaluation case and never trains or selects an accepted model.
"""
import argparse
import json
from pathlib import Path

import numpy as np
import torch

import coronary_case_data as data
import coronary_response_operator as response
import diagnose_coronary_representation as diagnostic
import train_coronary_boundary as pipeline
import train_coronary_response as training

SCHEMA = 'hemo-coronary-training-cohort-v1'


def source_paths():
    names = ['coronary_training_cohort.py', 'coronary_case_data.py', 'coronary_response_operator.py',
             'train_coronary_response.py', 'train_coronary_boundary.py', 'diagnose_coronary_representation.py']
    return sorted({str(Path('scripts')/name) for name in names+pipeline.DEPENDENCIES})


def create_contract(path, healthy):
    healthy = Path(healthy)
    config, manifest, old_root = training.setup()
    legacy = [item['case'] for item in manifest['cases'] if item['split'] == 'train']
    package = json.loads((healthy/'preparation.json').read_text())
    data.require(package['schema'] == data.SCHEMA and package['split'] == 'train', 'training package required')
    data.require(len(legacy) == 3 and package['case'] not in legacy, 'unique cohort cases')
    contract = {'schema': SCHEMA, 'source_sha256': {p: data.sha(p) for p in source_paths()},
                'legacy_source_fit': str(training.SOURCE_FIT),
                'legacy_config_sha256': data.sha(training.SOURCE_FIT/'training-config.json'),
                'legacy_manifest_sha256': data.sha(pipeline.MANIFEST),
                'legacy_native_admission_sha256': data.sha(old_root/'native/validation.json'),
                'legacy_cases': legacy, 'healthy_directory': str(healthy), 'healthy_case': package['case'],
                'healthy_preparation_sha256': data.sha(healthy/'preparation.json'),
                'case_order': legacy+[package['case']], 'split': 'training_only',
                'sampling_contract_sha256': package['sampling_contract_sha256'],
                'region_semantics': {'legacy': 'published selections with names not independently verified',
                                     'healthy': '25 nearest-outlet geodesic strata, not verified anatomical regions'},
                'objective': 'equal cases; existing half-global/half-equal-region loss with training-only RMS floors',
                'gate': 'every training case and region: velocity relative L2 < 0.2 and pressure-difference relative L2 < 0.3',
                'validation_evaluation_policy': 'not loaded by this adapter; a future frozen-candidate protocol must perform separate validation before reserved evaluation',
                'physical_units_verified': False, 'timestamps_verified': False,
                'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
                'scientific_acceptance': False}
    diagnostic.save(path, contract)
    return contract


def load_cohort(path):
    contract = json.loads(Path(path).read_text())
    data.require(contract['schema'] == SCHEMA and contract['split'] == 'training_only', 'training cohort schema')
    data.require(set(contract['source_sha256']) == set(source_paths()), 'cohort source set')
    for source, digest in contract['source_sha256'].items():
        data.require(data.sha(source) == digest, 'cohort source digest')
    source_fit = Path(contract['legacy_source_fit'])
    data.require(data.sha(source_fit/'training-config.json') == contract['legacy_config_sha256'], 'legacy config digest')
    config, manifest, old_root = training.setup(source_fit)
    data.require(data.sha(pipeline.MANIFEST) == contract['legacy_manifest_sha256']
                 and data.sha(old_root/'native/validation.json') == contract['legacy_native_admission_sha256'],
                 'legacy admission or manifest digest')
    items = [item for item in manifest['cases'] if item['split'] == 'train']
    data.require([item['case'] for item in items] == contract['legacy_cases'], 'legacy training case identity')
    healthy = Path(contract['healthy_directory'])
    data.require(data.sha(healthy/'preparation.json') == contract['healthy_preparation_sha256'], 'healthy preparation digest')
    package = json.loads((healthy/'preparation.json').read_text())
    data.require(package['split'] == 'train' and package['case'] == contract['healthy_case']
                 and package['sampling_contract_sha256'] == contract['sampling_contract_sha256'], 'healthy training identity')
    expected = [item['case'] for item in items]+[package['case']]
    data.require(expected == contract['case_order'] and len(set(expected)) == len(expected), 'cohort case order')
    excluded = {item['case'] for item in manifest['cases'] if item['split'] != 'train'}
    data.require(not excluded.intersection(expected), 'reserved split in training cohort')
    # Case identity and all contract guards above run before target loading.
    cases = [training.load_case(item, old_root, config) for item in items]
    for case in cases: diagnostic.training_regions(case, config)
    cases.append(data.load_case(healthy, with_training_targets=True))
    norm = pipeline.normalizer(cases)
    return cases, norm


def attach_training(cases, norm):
    data.require(norm['fit_cases'] == [c['case'] for c in cases]
                 and all(c['split'] == 'train' for c in cases), 'training normalization scope')
    statistics = []
    for case in cases:
        weights, stats = pipeline.regional.training_weights(case, norm)
        target = case['truth'][case['frames']].copy()
        target[:, :, 3] -= case['p_base'][case['frames']]
        target /= [norm['velocity_scale']]*3+[norm['pressure_scale']]
        case['target'] = torch.from_numpy(target.astype(np.float32))
        case['loss_weight'] = torch.from_numpy(weights)
        case['response_graph'] = response.prepare_graph(case, norm)
        case['response_conditions'] = response.conditions(case, norm)
        statistics.append(stats)
    return statistics


def prepare(healthy, out):
    out.mkdir(parents=True, exist_ok=False)
    contract = create_contract(out/'cohort.json', healthy)
    cases, norm = load_cohort(out/'cohort.json')
    statistics = attach_training(cases, norm)
    diagnostic.save(out/'normalization.json', norm)
    diagnostic.save(out/'loss-weight-statistics.json', statistics)
    # The existing trainer's complete training-gate implementation consumes this
    # cohort unchanged. A zero response is only a baseline/interface check.
    torch.set_num_threads(4); torch.manual_seed(20261026); torch.use_deterministic_algorithms(True)
    model = response.ResponseModel(8, 1); model.zero_response()
    baseline = training.assess_training(model, cases, norm, out, 0)
    assert not baseline['training_gate_passed']
    for row in baseline['cases']:
        assert row['metrics']['global']['velocity_relative_l2'] == 1.
        assert all(r['velocity_relative_l2'] == 1. for r in row['metrics']['regions'].values())
    diagnostic.save(out/'zero-response-baseline.json', baseline)
    record = {'schema': 'hemo-coronary-training-cohort-preparation-v1',
              'cohort_sha256': data.sha(out/'cohort.json'), 'case_order': contract['case_order'],
              'training_frames': sum(len(c['frames']) for c in cases),
              'case_frame_counts': {c['case']: len(c['frames']) for c in cases},
              'case_region_counts': {c['case']: len(c['regions']) for c in cases},
              'source_sha256': contract['source_sha256'],
              'case_input_sha256': {c['case']: c['source_sha256'] for c in cases},
              'model_training_performed': False, 'zero_response_training_gate_passed': False,
              'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
              'physical_units_verified': False, 'scientific_acceptance': False,
              'output_sha256': {p.name: data.sha(p) for p in out.iterdir() if p.is_file()}}
    diagnostic.save(out/'preparation.json', record)
    print(json.dumps({'training_cases': len(cases), 'training_frames': record['training_frames'],
                      'regions': record['case_region_counts'], 'model_training_performed': False}), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(); parser.add_argument('--healthy', type=Path, required=True)
    parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); prepare(args.healthy, args.output)
