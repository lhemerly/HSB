#!/usr/bin/env python3
"""Independently audit the synthetic bifurcation inlet comparison."""
import bisect
import csv
import hashlib
import json
import math
import sys
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main(source, run, comparison):
    receipt = json.loads((run/'execution.json').read_text())
    result = json.loads((comparison/'comparison.json').read_text())
    assert sha(source) == sha(run/'source.in') == receipt['source_sha256'] == result['run_source_sha256']
    assert sha(run/'results.csv') == receipt['result']['csv_sha256'] == result['run_output_sha256']
    assert sha(run/'solver.log') == result['run_log_sha256'] == receipt['solver_log_sha256']
    assert sha(run/'execution.json') == result['run_receipt_sha256']
    assert sha(comparison/'observations.csv') == result['observation_sha256']
    assert result['segment'] == 'seg0' and result['node_index'] == 0 and result['field'] == 'flow'
    assert result['role_asserted'] == 'unspecified' and result['log_checked_steps'] == 2000
    text = source.read_text()
    body = text.split('DATATABLE PULS_FLOW LIST', 1)[1].split('ENDDATATABLE', 1)[0]
    waveform = [tuple(map(float, line.split())) for line in body.splitlines() if line.strip()]
    assert len(waveform) == 256
    raw = [[float(x) for x in line.split()] for line in (run/'results_bifurcation_RCR_seg0_flow.dat').read_text().splitlines()]
    assert len(raw) == 11 and all(len(row) == 201 for row in raw)
    times = [i*.01087 for i in range(201)]
    with (comparison/'observations.csv').open(newline='') as f:
        observations = list(csv.DictReader(f))
    pairs = result['result']['pairs']
    assert len(pairs) == len(observations) == 99
    residuals=[]
    max_pair_error = 0.0
    source_times=[t for t, _ in waveform]
    for i, (obs, pair) in enumerate(zip(observations, pairs), 1):
        t=float(obs['time']); y=float(obs['value']); sigma=float(obs['stddev'])
        assert abs(t-(i+.5)*.01087) < 1e-14 and sigma == 1
        hi = bisect.bisect_right(source_times, t)
        left, right = waveform[hi-1], waveform[hi]
        expected_observation = left[1] + (right[1]-left[1])*(t-left[0])/(right[0]-left[0])
        assert abs(y-expected_observation) < 1e-12
        upper = bisect.bisect_left(times, t)
        alpha = (t-times[upper-1])/(times[upper]-times[upper-1])
        prediction = (1-alpha)*raw[0][upper-1] + alpha*raw[0][upper]
        residual = prediction-y
        max_pair_error=max(max_pair_error,abs(pair['prediction']-prediction),abs(pair['residual']-residual),abs(pair['standardized_residual']-residual))
        assert pair['time'] == t and pair['observed'] == y and pair['stddev'] == sigma
        residuals.append(residual)
    metrics=result['result']
    expected={'bias':sum(residuals)/len(residuals),'mean_absolute_error':sum(map(abs,residuals))/len(residuals),
              'root_mean_square_error':math.sqrt(sum(x*x for x in residuals)/len(residuals)),
              'max_absolute_error':max(map(abs,residuals))}
    assert max_pair_error < 1e-10
    assert all(abs(metrics[k]-v) < 1e-10 for k,v in expected.items())
    assert abs(metrics['standardized_rmse']-expected['root_mean_square_error']) < 1e-10
    print(json.dumps({'status':'passed','samples':len(pairs),'max_pair_arithmetic_error':max_pair_error,
                      'metrics':expected,'scope':'synthetic same-input waveform; not independent patient or clinical validation'},indent=2))


if __name__ == '__main__':
    if len(sys.argv) != 4:
        raise SystemExit('usage: audit_svoned_observation_demo.py SOURCE RUN_DIR COMPARISON_DIR')
    main(*map(Path,sys.argv[1:]))
