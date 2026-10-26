#!/usr/bin/env python3
"""Independently check index counts, frozen stage equality and native timings."""
import argparse
import hashlib
import json
from pathlib import Path
import statistics

import numpy as np


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def read(path):
    return json.loads(Path(path).read_text())


def expected_layout(graph):
    nodes = graph['nodes']['rows']
    result = dict(groups=0, padded_message_indices=0, node_restore_indices=0,
                  total_indices=0, maximum_degree=0, legacy_padded_message_indices=0)
    for edge_set in graph['edge_sets']:
        counts = np.bincount([e[1] for e in edge_set['edges']], minlength=nodes)
        degree = int(counts.max())
        # Enumerate mathematical degree intervals independently of Rust's bit key.
        sizes = []
        if np.any(counts == 0):
            sizes.append((int(np.sum(counts == 0)), 0))
        low, high = 1, 1
        while low <= degree:
            selected = counts[(counts >= low) & (counts <= high)]
            if len(selected):
                sizes.append((len(selected), int(selected.max())))
            low, high = high+1, high*2
        compact = sum(rows*width for rows, width in sizes)
        assert compact <= 2*len(edge_set['edges'])
        dense = nodes*degree
        if dense <= compact+nodes:
            groups, slots, restore = 1, dense, 0
        else:
            groups, slots, restore = len(sizes), compact, nodes
        result['groups'] += groups
        result['padded_message_indices'] += slots
        result['node_restore_indices'] += restore
        result['total_indices'] += slots+restore
        result['maximum_degree'] = max(result['maximum_degree'], degree)
        result['legacy_padded_message_indices'] += dense
    assert result['total_indices'] <= result['legacy_padded_message_indices']
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('output', type=Path)
    args = parser.parse_args()
    assert not args.output.exists()
    inputs = read(args.root/'prechange/checks.json')['inputs']
    hub = args.root/'hubs'
    inputs['hubs'] = [str(hub/'model.json'), str(hub/'graph.json'), str(hub)]
    records = []
    for name, (model, graph_path, reference) in inputs.items():
        layout = expected_layout(read(graph_path))
        for backend in ['cpu', 'gpu']:
            key = name+'-'+backend
            baseline = args.root/('legacy-hubs' if name == 'hubs' else 'prechange')/key
            native = args.root/'native'/key
            old, new = read(baseline/'native.json'), read(native/'native.json')
            assert new['reduction'] == layout, (key, new['reduction'], layout)
            assert old['backend'] == new['backend'] and old['nodes'] == new['nodes']
            assert old['maximum_repeat_difference'] == new['maximum_repeat_difference'] == 0.
            assert len(old['inference_including_graph_upload_readback_seconds']) >= 3
            assert len(new['inference_including_graph_upload_readback_seconds']) >= 3
            if backend == 'gpu':
                assert new['backend']['device_type'] == 'DiscreteGpu'
                assert new['backend']['api'] == 'Vulkan' and '6600' in new['backend']['name']
            parity = read(args.root/'native'/(key+'-parity.json'))
            assert parity['passed'] and not parity['scientific_accuracy_evaluation']
            assert parity['native_manifest_sha256'] == sha(native/'native.json')
            errors = []
            for a, b in zip(old['trace'], new['trace'], strict=True):
                assert a['stage'] == b['stage'] and a['shape'] == b['shape']
                x = np.fromfile(baseline/a['file'], dtype='<f4').astype(np.float64)
                y = np.fromfile(native/b['file'], dtype='<f4').astype(np.float64)
                assert len(x) == len(y) == np.prod(a['shape'])
                assert np.isfinite(x).all() and np.isfinite(y).all()
                error = np.abs(x-y)
                relative = float(np.linalg.norm(x-y)/max(np.linalg.norm(x), 1e-30))
                peak = float(error.max()/max(np.abs(x).max(), 1e-30))
                assert relative <= 2e-5 and peak <= 5e-5
                assert np.all(error <= 3e-5+2e-5*np.abs(x))
                errors.append({'stage': a['stage'], 'relative_l2': relative,
                    'maximum_absolute_error': float(error.max()), 'exact': bool(np.array_equal(x, y)),
                    'old_sha256': sha(baseline/a['file']), 'new_sha256': sha(native/b['file'])})
            before = old['inference_including_graph_upload_readback_seconds']
            after = new['inference_including_graph_upload_readback_seconds']
            assert all(np.isfinite(t) and t > 0 for t in before+after)
            records.append({'case': name, 'backend': backend, 'layout': layout,
                'before_median_ms': 1000*statistics.median(before),
                'after_median_ms': 1000*statistics.median(after),
                'ratio_after_over_before': statistics.median(after)/statistics.median(before),
                'old_times_seconds': before, 'new_times_seconds': after, 'stages': errors,
                'provenance_sha256': {str(p): sha(p) for p in [Path(model), Path(graph_path),
                    Path(reference)/'reference.json', baseline/'native.json', native/'native.json',
                    args.root/'native'/(key+'-parity.json')]}})
    result = {'schema': 'hemo-mgn-reduction-audit-v1', 'passed': True, 'comparisons': records,
              'script_sha256': sha(Path(__file__)), 'model_coefficients_changed': False,
              'graph_features_or_edges_changed': False, 'timing_is_general_latency_acceptance': False,
              'scientific_accuracy_evaluation': False, 'full_system_complete': False}
    with args.output.open('x') as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write('\n')
    print(json.dumps({'passed': True, 'comparisons': len(records),
        'stages': sum(len(r['stages']) for r in records),
        'timings': [{k: r[k] for k in ['case', 'backend', 'before_median_ms', 'after_median_ms']}
                    for r in records]}, allow_nan=False))


if __name__ == '__main__':
    main()
