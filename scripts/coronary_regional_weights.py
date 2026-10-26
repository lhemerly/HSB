#!/usr/bin/env python3
"""Explicit training-only regional RMS floor; inference and gates are unchanged."""
import copy

import numpy as np

import coronary_region_objective as original


def fit(case, norm, floor):
    assert np.isfinite(floor) and .001 <= floor <= .1
    # Retain all source module's shape, finite-value, training-role and weight
    # validation. Its default path must remain bit-for-bit reproducible.
    baseline, statistics = original.training_weights(case, norm)
    if floor == original.SCALE_FLOOR_FRACTION:
        return baseline, statistics
    result = np.repeat((original.GLOBAL_FRACTION*case['weights'])[:, None], 4, axis=1)
    statistics = copy.deepcopy(statistics)
    scales = np.array([norm['velocity_scale'], norm['pressure_scale']])
    for region, row in zip(case['regions'], statistics['regions'], strict=True):
        effective = np.maximum([row['velocity_component_rms'], row['pressure_difference_rms']], floor*scales)
        ratio = (scales/effective)**2
        result += ((1-original.GLOBAL_FRACTION)/len(case['regions']))*region['weights'][:, None]*ratio[[0, 0, 0, 1]]
        row['effective_scales'] = effective.tolist()
    assert np.isfinite(result).all() and np.all(result >= 0)
    statistics['scale_floor_fraction'] = floor
    return result.astype(np.float32), statistics


def absolute_gate(rows):
    """The existing absolute errors, without a loss floor or aggregate masking."""
    values = [m for row in rows for m in [row['metrics']['global'], *row['metrics']['regions'].values()]]
    velocity = max(m['velocity_relative_l2'] for m in values)
    pressure = max(m['pressure_difference_relative_l2'] for m in values)
    assert np.isfinite([velocity, pressure]).all() and velocity >= 0 and pressure >= 0
    return {'maximum_velocity_relative_l2': velocity, 'maximum_pressure_difference_relative_l2': pressure,
            'maximum_threshold_ratio': max(velocity/.2, pressure/.3),
            'passed': velocity < .2 and pressure < .3}
