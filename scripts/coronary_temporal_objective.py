#!/usr/bin/env python3
"""Bounded training-only temporal metric, fitted from boundary inputs alone."""
import numpy as np
import torch


def fit(flow, pressure, split, condition_limit=100.):
    assert split == 'train', 'temporal training metric requires a training case'
    assert np.isfinite(condition_limit) and 1 <= condition_limit <= 10000
    flow = np.asarray(flow, dtype=np.float64)
    pressure = np.asarray(pressure, dtype=np.float64)
    assert flow.ndim == 2 and flow.shape[1] == 6 and 3 <= len(flow) <= 256
    assert pressure.ndim == 3 and pressure.shape[0] == len(flow)
    assert 1 <= pressure.shape[1] <= 31 and pressure.shape[2] == 3
    x = np.column_stack([flow, pressure.reshape(len(flow), -1)])
    assert np.isfinite(x).all()
    # Per-column max scaling prevents overflow/underflow in the RMS. A zero
    # history contributes no direction. No target fields enter this fitting.
    maximum = np.max(np.abs(x), axis=0)
    active = maximum > 0
    z = x[:, active]/maximum[active]
    rms = np.sqrt(np.mean(z*z, axis=0))
    z = z/rms
    n = len(x)
    gram = z @ z.T/max(z.shape[1], 1)
    eigenvalues, vectors = np.linalg.eigh(gram)
    largest = max(float(eigenvalues[-1]), 0.)
    assert eigenvalues[0] >= -1e-10*max(largest, 1.)
    eigenvalues = np.maximum(eigenvalues, 0.)
    if largest == 0 or condition_limit == 1:
        precision_values = np.ones(n)
        transform = np.eye(n)
    else:
        precision_values = largest/np.maximum(eigenvalues, largest/condition_limit)
        precision_values /= precision_values.mean()
        transform = (vectors*np.sqrt(precision_values)) @ vectors.T
    assert np.isfinite(transform).all()
    return transform.astype(np.float32), {
        'schema': 'hemo-coronary-temporal-metric-v1', 'split': split,
        'frames': n, 'columns': x.shape[1], 'active_columns': active.tolist(),
        'column_maximum': maximum.tolist(), 'active_scaled_rms': rms.tolist(),
        'condition_limit': float(condition_limit), 'gram_eigenvalues': eigenvalues.tolist(),
        'precision_eigenvalues': precision_values.tolist(),
        'mean_precision': float(precision_values.mean()),
        'precision_condition': float(precision_values.max()/precision_values.min()),
        'target_fields_used': False, 'inference_transform': False}


def loss(error, weights, transform):
    assert error.ndim == 3 and error.shape[2] == 4
    assert weights.shape == error.shape[1:] and transform.shape == (len(error), len(error))
    residual = torch.einsum('st,tnc->snc', transform, error)
    return (residual.square()*weights[None]).sum(dim=(1, 2)).mean()/4
