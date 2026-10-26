#!/usr/bin/env python3
"""Affine residual heads over frozen spatial contexts and an additive base."""
import numpy as np
import torch

import coronary_linear_heads as original
from coronary_linear_heads import coefficients, frozen_record, install


def features(model, context):
    def prefix(decoder, value):
        assert decoder.norm is None and len(decoder.layers) == 3
        for layer in decoder.layers[:-1]:
            value = torch.relu(layer(value))
        return torch.cat([value, torch.ones((len(value), 1), dtype=value.dtype)], dim=1)
    with torch.inference_mode():
        flow = prefix(model.flow_decoder, context['flow_input']).numpy()
        pressure = prefix(model.pressure_decoder, context['pressure_input']).reshape(context['n'], context['outlets'], -1).numpy()
    assert 9 <= flow.shape[1] == pressure.shape[2] <= 129
    assert np.isfinite(flow).all() and np.isfinite(pressure).all()
    return flow, pressure


def design(flow_features, pressure_features, flow, pressure):
    f = np.asarray(flow_features, dtype=np.float64)
    p = np.asarray(pressure_features, dtype=np.float64)
    q = np.asarray(flow, dtype=np.float64)
    boundary = np.asarray(pressure, dtype=np.float64)
    assert f.ndim == 2 and 1 <= len(f) <= 8192 and 9 <= f.shape[1] <= 129
    assert p.ndim == 3 and p.shape[0] == len(f) and p.shape[2] == f.shape[1] and 1 <= p.shape[1] <= 31
    assert q.shape == (6,) and boundary.shape == (p.shape[1], 3)
    assert all(np.isfinite(x).all() for x in [f, p, q, boundary])
    a = (f[:, None, :]*q[None, :, None]).reshape(len(f), -1)
    b = np.einsum('njh,jl->nlh', p, boundary).reshape(len(f), -1)
    return np.column_stack([a, b])


def base_field(context, flow, pressure):
    """Float64 realization of the unchanged float32 base response kernels."""
    a = context['flow_base'].numpy().astype(np.float64)
    b = context['pressure_base'].numpy().astype(np.float64)
    q = np.asarray(flow, dtype=np.float64)
    p = np.asarray(pressure, dtype=np.float64)
    assert a.shape == (context['n'], 6, 4) and b.shape == (context['n'], context['outlets'], 3, 4)
    assert q.ndim == 2 and q.shape[1] == 6 and len(q) > 0
    assert p.shape == (len(q), context['outlets'], 3)
    assert all(np.isfinite(x).all() for x in [a, b, q, p])
    return np.einsum('nkc,tk->tnc', a, q)+np.einsum('njlc,tjl->tnc', b, p)


class Factor(original.Factor):
    """Reuse streaming QR/SVD with a bound for 128-wide residual decoders."""
    def __init__(self, columns, outputs):
        assert 1 <= columns <= 1161 and 1 <= outputs <= 4
        self.columns = columns
        self.outputs = outputs
        self.r = np.zeros((0, columns+outputs))
        self.rows = 0
