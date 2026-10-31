#!/usr/bin/env python3
"""Check prefix identity and outcomes of an explicitly experimental predictor sweep."""
import hashlib
import json
import sys
from pathlib import Path


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    if len(sys.argv) != 4:
        raise SystemExit('usage: audit_objective_predictor_experiment.py EXPERIMENT_DIRECTORY ORIGINAL_TRACE OUTPUT_JSON')
    directory = Path(sys.argv[1]); modes = {'half': 0.5, 'quarter': 0.25, 'one': 1.0, 'negativehalf': -0.5, 'tenth': 0.1, 'negativeone': -1.0, 'two': 2.0, 'negativetwo': -2.0}
    reference = None; outcomes = []
    for mode in modes:
        prefix = f'after-{mode}-32'; trace = directory / f'{prefix}.json.partial.jsonl'
        events = [json.loads(line) for line in trace.read_bytes().splitlines()]
        assert events[0]['event'] == 'initial' and events[-1]['event'] == 'failed'
        rows = [event['data'] for event in events if event['event'] == 'accepted']
        assert len(rows) == 8 and len(events) == 10 and rows[-1]['time_s'] == 0.002
        if reference is None: reference = rows
        assert rows == reference
        assert (directory / f'{prefix}.exit').read_text().strip() == '1'
        outcomes.append({'mode': mode, 'acceleration_coefficient': modes[mode], 'accepted_steps':len(rows), 'failure': events[-1]['error'],
                         'trace_sha256':digest(trace), 'log_sha256':digest(directory / f'{prefix}.log')})
    original = Path(sys.argv[2])
    baseline = [event['data'] for event in map(json.loads, original.read_bytes().splitlines()) if event['event'] == 'accepted']
    assert len(baseline) == len(reference)
    assert all(all(current[key] == value for key, value in old.items()) for old, current in zip(baseline, reference))
    result = {'outcomes': outcomes, 'same_accepted_prefix':True,
              'original_trace_sha256':digest(original), 'original_physical_fields_match':True,
              'scope':'Synthetic 32-step sweep with the experimental acceleration predictor enabled only after 2 ms. Prefix comparison and observed failure only; no conclusion for all predictors.'}
    Path(sys.argv[3]).write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('experimental predictor prefix and failure audit passed')


if __name__ == '__main__':
    main()
