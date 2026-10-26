#!/usr/bin/env python3
"""Training-only regional affine minima; these are diagnostics, not candidates.

An individual regional least-squares minimum tests a necessary condition for
joint velocity feasibility. Numerical rank truncation is reported explicitly:
it cannot prove infeasibility in discarded directions or in another model.
"""
import argparse
from pathlib import Path
import shutil
import time

import numpy as np
import scipy.linalg
import torch

import coronary_spatial_heads as linear
import coronary_spatial_response as spatial
import diagnose_coronary_representation as io
import fit_coronary_spatial_heads as preceding
from prepare_coronary_reference import sha

INITIAL = Path('data/coronary-spatial-heads-validation/fit')
CUTOFFS = [1e-8, 1e-10, 1e-12]
ADDED = ['diagnose_coronary_velocity_feasibility.py', 'validate_coronary_velocity_feasibility.py']


def binding():
    contract = io.read(INITIAL/'contract.json'); selected = io.read(INITIAL/'selection.json')
    done = io.read(INITIAL/'completion.json')
    assert done['sources_unchanged'] and done['initial_unchanged']
    assert selected['selected'] == 'fourier/rcond-1e-03'
    for name in ['contract', 'normalization', 'model']:
        assert sha(INITIAL/(name+'.json')) == selected[name+'_sha256']
    for p, h in contract['sources_sha256'].items():
        assert sha(p) == h == sha(INITIAL/'sources'/Path(p).name)
    names = ['contract.json', 'selection.json', 'completion.json', 'normalization.json', 'model.json',
             'fourier/features.json', selected['selected']+'/solve.npz']
    names += ['fourier/features/'+x['case']+'.npz' for x in io.read(INITIAL/'fourier/features.json')]
    return contract, selected, {p: sha(INITIAL/p) for p in names}


def prepare():
    _, selected, bound = binding()
    _, _, config, manifest, source, cases, norm, _ = preceding.prepare()
    assert norm == io.read(INITIAL/'normalization.json')
    model = spatial.load_model(io.read(INITIAL/'model.json'))
    contexts = {c['case']: model.context(c['response_graph']) for c in cases}
    caches = {}
    for case in cases:
        assert case['split'] == 'train'
        key = case['case']; caches[key] = linear.features(model, contexts[key])
        with np.load(INITIAL/'fourier/features'/(key+'.npz')) as saved:
            for name, value in zip(['flow_features', 'pressure_features'], caches[key], strict=True):
                np.testing.assert_array_equal(saved[name], value)
            for name, value in zip(['flow', 'pressure'], case['response_conditions'], strict=True):
                np.testing.assert_array_equal(saved[name], value)
            for name in ['flow_base', 'pressure_base']:
                np.testing.assert_array_equal(saved[name], contexts[key][name])
    return selected, bound, config, manifest, source, cases, norm, model, contexts, caches


def weighted_system(design, residual, truth, weights, split):
    """Rows are all frames and positive-volume nodes; three velocity outputs."""
    assert split == 'train'
    a = np.asarray(design, dtype=np.float64); e = np.asarray(residual, dtype=np.float64)
    y = np.asarray(truth, dtype=np.float64); w = np.asarray(weights, dtype=np.float64)
    assert a.ndim == 3 and 1 <= a.shape[0] <= 64 and 1 <= a.shape[1] <= 8192 and 1 <= a.shape[2] <= 1161
    assert e.shape == y.shape == a.shape[:2]+(3,) and w.shape == a.shape[1:2]
    assert all(np.isfinite(x).all() for x in [a, e, y, w])
    assert np.all(w >= 0) and abs(w.sum()-1) < 1e-12
    signal = float(np.sum(y*y*w[None, :, None]))
    assert signal > 0 and np.isfinite(signal)
    active = w > 0; scale = np.sqrt(w[active]/signal)
    return (a[:, active]*scale[None, :, None]).reshape(-1, a.shape[2]), (e[:, active]*scale[None, :, None]).reshape(-1, 3)


def solve(a, b):
    """QR before SVD; exact zero columns omitted, other truncation explicit."""
    assert a.ndim == b.ndim == 2 and len(a) == len(b) and b.shape[1] == 3
    assert len(a) > 0 and 1 <= a.shape[1] <= 1161
    assert np.isfinite(a).all() and np.isfinite(b).all()
    scales = np.linalg.norm(a, axis=0); active = scales > 0
    assert active.any()
    scaled = a[:, active]/scales[active]
    r = scipy.linalg.qr(np.column_stack([scaled, b]), mode='r', check_finite=False)[0][:min(len(a), scaled.shape[1]+3)]
    matrix = r[:, :scaled.shape[1]]; rhs = r[:, scaled.shape[1]:]
    u, singular, vt = np.linalg.svd(matrix, full_matrices=False)
    rows = []; values = []
    for cutoff in CUTOFFS:
        keep = singular > cutoff*singular[0]
        scaled_delta = (vt[keep].T/singular[keep]) @ (u[:, keep].T @ rhs)
        delta = np.zeros((a.shape[1], 3)); delta[active] = scaled_delta/scales[active, None]
        error = a @ delta-b
        # A stationary residual is evidence of a numerical least-squares
        # optimum, not a rigorous certificate for arbitrarily large weights.
        stationarity = np.linalg.norm(scaled.T @ error)/(np.linalg.norm(scaled)*max(np.linalg.norm(error), np.finfo(float).tiny))
        rows.append({'cutoff': cutoff, 'rank': int(keep.sum()), 'active_columns': int(active.sum()),
            'exact_zero_columns': int((~active).sum()), 'retained_condition': float(singular[0]/singular[keep][-1]),
            'velocity_relative_l2': float(np.linalg.norm(error)),
            'initial_velocity_relative_l2': float(np.linalg.norm(b)), 'relative_stationarity': float(stationarity),
            'maximum_coefficient_increment': float(np.abs(delta).max()),
            'full_active_column_rank': bool(keep.sum() == active.sum())})
        values.append(delta)
    return r, scales, singular, values, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__); parser.add_argument('--output', type=Path, required=True)
    args = parser.parse_args(); args.output.mkdir(parents=True, exist_ok=False)
    start = time.monotonic(); torch.set_num_threads(4); torch.use_deterministic_algorithms(True)
    previous, selected, initial = binding(); sources = dict(previous['sources_sha256'])
    for name in ADDED: sources['scripts/'+name] = sha('scripts/'+name)
    (args.output/'sources').mkdir()
    for p in sources: shutil.copyfile(p, args.output/'sources'/Path(p).name)
    failed = [(c['case'], name) for c in selected['reports'][selected['selected']]['cases']
              for name, m in c['metrics']['regions'].items() if m['velocity_relative_l2'] >= .2]
    contract = {'schema': 'hemo-coronary-velocity-feasibility-v1', 'initial': str(INITIAL),
        'initial_sha256': initial, 'sources_sha256': sources, 'regions': failed, 'cutoffs': CUTOFFS,
        'scope': 'independent fits of each failing training region using the same frozen Fourier features; velocity head increments only; pressure fixed',
        'interpretation': 'necessary regional numerical feasibility diagnostic; truncated ranks do not prove unrestricted affine infeasibility; no generalization claim',
        'candidate_selection': False, 'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
        'scientific_acceptance': False}
    io.save(args.output/'contract.json', contract)
    _, bound, _, _, source, cases, norm, model, contexts, caches = prepare(); assert bound == initial
    coefficient = linear.coefficients(model); original = model.export(); reports = []
    io.save(args.output/'normalization.json', norm)
    for case in cases:
        names = [name for key, name in failed if key == case['case']]
        if not names: continue
        f, p = caches[case['case']]; q, boundary = (x.numpy() for x in case['response_conditions'])
        design = np.stack([linear.design(f, p, qt, pt) for qt, pt in zip(q, boundary, strict=True)])
        fixed = linear.base_field(contexts[case['case']], q, boundary)
        truth = preceding.target(case, norm)[:, :, :3]
        residual = truth-fixed[:, :, :3]-design @ coefficient[:, :3]
        for name in names:
            directory = args.output/(case['case']+'-'+name); directory.mkdir()
            region = next(x for x in case['regions'] if x['name'] == name)
            a, b = weighted_system(design, residual, truth, region['weights'], case['split'])
            factor, scales, singular, deltas, rows = solve(a, b)
            np.savez_compressed(directory/'solve.npz', factor=factor, scales=scales, singular=singular,
                                deltas=np.stack(deltas), initial_coefficients=coefficient)
            for delta, row in zip(deltas, rows, strict=True):
                values = coefficient.copy(); values[:, :3] += delta; linear.install(model, values)
                assert linear.frozen_record(model.export()) == linear.frozen_record(original)
                np.testing.assert_array_equal(linear.coefficients(model)[:, 3], coefficient[:, 3])
                result = preceding.assess(model, cases, norm, caches, contexts, directory/f"rcond-{row['cutoff']:.0e}")
                row['exported_report'] = result
                row['exported_target_region_velocity'] = next(x for x in result['cases'] if x['case'] == case['case'])['metrics']['regions'][name]['velocity_relative_l2']
            report = {'case': case['case'], 'region': name, 'rows': len(a), 'columns': a.shape[1],
                      'selection_sha256': region['selection_sha256'], 'solve_sha256': sha(directory/'solve.npz'), 'fits': rows}
            io.save(directory/'report.json', report); reports.append(report)
            print(case['case'], name, [(x['rank'], x['velocity_relative_l2'], x['exported_target_region_velocity']) for x in rows], flush=True)
        linear.install(model, coefficient)
    assert sources == {p: sha(p) for p in sources} and initial == binding()[2]
    assert model.export() == original and not list(source.rglob('*0143*'))
    io.save(args.output/'completion.json', {'sources_unchanged': True, 'initial_unchanged': True,
        'regions': reports, 'validation_assets_loaded': False, 'evaluation_assets_loaded': False,
        'candidate_selected': False, 'scientific_acceptance': False, 'wall_seconds': time.monotonic()-start})


if __name__ == '__main__': main()
