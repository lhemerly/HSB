#!/usr/bin/env python3
"""Frozen-feature linearization and bounded-rank least squares for response heads."""
import copy

import numpy as np
import torch


def features(model, graph):
    """Return exact float32 activations entering the two final affine layers."""
    def prefix(decoder, value):
        assert decoder.norm is None and len(decoder.layers) == 3
        for layer in decoder.layers[:-1]: value = torch.relu(layer(value))
        return torch.cat([value, torch.ones((len(value), 1), dtype=value.dtype)], dim=1)
    with torch.inference_mode():
        latent = model.geometry(graph['nodes'], graph['attributes'], graph['index'])
        n = graph['n']; selected = graph['port_edge_index']; pairs = graph['index'][selected]
        joined = torch.cat([latent[pairs[:, 1]], latent[pairs[:, 0]], graph['attributes'][selected]], dim=1)
        flow = prefix(model.flow_decoder, latent[:n]).numpy()
        pressure = prefix(model.pressure_decoder, joined).reshape(n, graph['outlet_slots'], -1).numpy()
    assert flow.shape[1] == pressure.shape[2] and 9 <= flow.shape[1] <= 65
    assert np.isfinite(flow).all() and np.isfinite(pressure).all()
    return flow, pressure


def coefficients(model):
    rows = []
    for decoder, terms in [(model.flow_decoder, 6), (model.pressure_decoder, 3)]:
        layer = decoder.layers[-1]
        w = layer.weight.detach().numpy().reshape(terms, 4, -1).transpose(0, 2, 1)
        b = layer.bias.detach().numpy().reshape(terms, 1, 4)
        rows.append(np.concatenate([w, b], axis=1).reshape(-1, 4))
    return np.concatenate(rows).astype(np.float64)


def install(model, values):
    h = model.flow_decoder.layers[-1].in_features+1
    values = np.asarray(values, dtype=np.float64)
    assert values.shape == (9*h, 4) and np.isfinite(values).all()
    cast = values.astype(np.float32); assert np.isfinite(cast).all()
    before = model.export()
    with torch.no_grad():
        for decoder, block, terms in [(model.flow_decoder, cast[:6*h], 6), (model.pressure_decoder, cast[6*h:], 3)]:
            block = block.reshape(terms, h, 4)
            decoder.layers[-1].weight.copy_(torch.from_numpy(block[:, :-1].transpose(0, 2, 1).reshape(terms*4, h-1)))
            decoder.layers[-1].bias.copy_(torch.from_numpy(block[:, -1].reshape(-1)))
    np.testing.assert_array_equal(coefficients(model), cast.astype(float))
    assert frozen_record(before) == frozen_record(model.export())


def frozen_record(record):
    record = copy.deepcopy(record)
    for name in ['flow_decoder', 'pressure_decoder']: record[name]['layers'][-1] = None
    return record


def design(flow_features, pressure_features, flow, pressure):
    f = np.asarray(flow_features, dtype=np.float64); p = np.asarray(pressure_features, dtype=np.float64)
    q = np.asarray(flow, dtype=np.float64); boundary = np.asarray(pressure, dtype=np.float64)
    assert f.ndim == 2 and 1 <= len(f) <= 8192 and 9 <= f.shape[1] <= 65
    assert p.ndim == 3 and p.shape[0] == len(f) and p.shape[2] == f.shape[1] and 1 <= p.shape[1] <= 31
    assert q.shape == (6,) and boundary.shape == (p.shape[1], 3)
    assert all(np.isfinite(x).all() for x in [f, p, q, boundary])
    # Column order is term, hidden feature including bias; outputs are shared.
    a = (f[:, None, :]*q[None, :, None]).reshape(len(f), -1)
    b = np.einsum('njh,jl->nlh', p, boundary).reshape(len(f), -1)
    return np.column_stack([a, b])


class Factor:
    """Streaming QR of [weighted design, weighted residual], never A.T @ A."""
    def __init__(self, columns, outputs):
        assert 1 <= columns <= 585 and 1 <= outputs <= 4
        self.columns = columns; self.outputs = outputs
        self.r = np.zeros((0, columns+outputs)); self.rows = 0

    def add(self, x, residual, weight, split):
        assert split == 'train'
        x = np.asarray(x, dtype=np.float64); residual = np.asarray(residual, dtype=np.float64)
        weight = np.asarray(weight, dtype=np.float64)
        assert x.ndim == 2 and 1 <= len(x) <= 8192 and x.shape[1] == self.columns
        assert residual.shape == (len(x), self.outputs) and weight.shape == (len(x),)
        assert all(np.isfinite(a).all() for a in [x, residual, weight]) and np.all(weight >= 0)
        assert np.any(weight > 0)
        block = np.column_stack([x, residual])*np.sqrt(weight)[:, None]
        self.r = np.linalg.qr(np.vstack([self.r, block]), mode='r')
        self.rows += len(x)
        assert np.isfinite(self.r).all()

    def solve(self, cutoff):
        assert np.isfinite(cutoff) and 1e-6 <= cutoff <= 1e-2 and self.rows > 0
        a = self.r[:, :self.columns]; b = self.r[:, self.columns:]
        norms = np.linalg.norm(a, axis=0)
        assert norms.max() > 0
        scale = np.maximum(norms, norms.max()*1e-6)
        u, singular, vt = np.linalg.svd(a/scale, full_matrices=False)
        keep = singular > cutoff*singular[0]; assert np.any(keep)
        scaled = vt[keep].T @ ((u[:, keep].T @ b)/singular[keep, None])
        delta = scaled/scale[:, None]
        assert np.isfinite(delta).all()
        return delta, {'cutoff': float(cutoff), 'rows': self.rows, 'columns': self.columns,
            'rank': int(np.count_nonzero(keep)), 'retained_condition': float(singular[0]/singular[keep][-1]),
            'scale_floor_fraction': 1e-6, 'scales': scale.tolist(), 'singular_values': singular.tolist(),
            'weighted_residual_before': float(np.sum(b*b)),
            'weighted_residual_after': float(np.sum((a @ delta-b)**2)),
            'maximum_coefficient_change': float(np.max(np.abs(delta)))}
