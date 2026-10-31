#!/usr/bin/env python3
"""Evaluate the pinned, externally obtained Physiome generated BR77 derivative.

Pass the independently extracted reference module as the sole argument. Its
SHA-256 must match the audited extraction from the published exposure. This
script changes the stimulus only; it replaces NumPy scalar operators with
mathematically equivalent Python scalar operators to accelerate RK4.
"""
import hashlib
import importlib.util
import json
import math
from pathlib import Path
import sys

EXPECTED = 'c9fc4b69ccddf497c77fd3f0da50afc513a39d21da8f036a2b257fc108c45c9e'
reference_path = Path(sys.argv[1])
if hashlib.sha256(reference_path.read_bytes()).hexdigest() != EXPECTED:
    raise SystemExit('Unexpected reference module digest')
spec = importlib.util.spec_from_file_location('reference_br77', reference_path)
ref = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ref)
ref.exp = math.exp
ref.log = math.log
ref.power = pow
ref.floor = math.floor
ref.greater_equal = lambda a, b: a >= b
ref.less_equal = lambda a, b: a <= b
ref.custom_piecewise = lambda case: case[1] if case[0] else case[3]

samples = [0, 10, 11, 20, 50, 100, 200, 300]
probe_states = [
    [-84.624, .011, .988, .975, 1e-4, .003, .994, .0001],
    [-80., .02, .9, .9, .00012, .01, .9, .02],
    [-20., .7, .2, .3, .0005, .2, .6, .3],
    [20., .9, .05, .2, .001, .8, .1, .5],
    [-47.000001, .2, .7, .8, .0002, .1, .8, .2],
    [-23.000001, .3, .6, .7, .0003, .2, .7, .3],
]
initial, constants = ref.initConsts()
# Force the generated stimulus expression to be active at t=0. Each segment
# explicitly sets its constant amplitude; this avoids sampling a jump.
constants[5], constants[6], constants[8], constants[9] = 0., 1000., 1000., 1000.

def derivative(state, stimulus):
    constants[7] = stimulus
    return ref.computeRates(0., state, constants)


def trajectory(dt):
    state = list(initial)
    points = [list(state)]
    for start, end in zip(samples, samples[1:]):
        stimulus = .5 if start == 10 else 0.
        steps = round((end - start) / dt)
        assert abs(steps * dt - (end - start)) < 1e-12
        for _ in range(steps):
            k1 = derivative(state, stimulus)
            k2 = derivative([y + .5 * dt * k for y, k in zip(state, k1)], stimulus)
            k3 = derivative([y + .5 * dt * k for y, k in zip(state, k2)], stimulus)
            k4 = derivative([y + dt * k for y, k in zip(state, k3)], stimulus)
            state = [y + dt * (a + 2*b + 2*c + d) / 6
                     for y, a, b, c, d in zip(state, k1, k2, k3, k4)]
        points.append(state)
    return points


coarse, fine = trajectory(.005), trajectory(.0025)
max_delta = [max(abs(a[i] - b[i]) for a, b in zip(coarse, fine)) for i in range(8)]
limits = [.005, 1e-5, 1e-5, 1e-5, 1e-8, 1e-5, 1e-5, 1e-5]
if not all(math.isfinite(x) and x < lim for x, lim in zip(max_delta, limits)):
    raise SystemExit(f'Reference refinement failed: {max_delta}')
result = {
    'reference_module_sha256': EXPECTED,
    'source': 'https://models.physiomeproject.org/e/c1/beeler_reuter_1977.cellml/%40%40cellml_codegen/Python',
    'sample_times_ms': samples,
    'rk4_dt_ms': .0025,
    'reference_refinement_max_difference': max_delta,
    'states': fine,
    'rate_probes': [{'state': state, 'stimulus_ua_mm2': .123, 'rates': derivative(state, .123)}
                    for state in probe_states],
}
print(json.dumps(result, indent=2, sort_keys=True, allow_nan=False))
