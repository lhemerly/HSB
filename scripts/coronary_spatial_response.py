#!/usr/bin/env python3
"""Geometry-only residual response kernels with optional multiscale descriptors."""
import hashlib
import json

import numpy as np
import torch

import coronary_response_operator as original
from train_pulsatile_meshgraphnet import Mlp

SCHEMA = 'hemo-coronary-spatial-response-v1'
FREQUENCIES = [1, 2, 4, 8, 16, 32]
CHANNELS = [0, 1, 2, 6, 7]  # canonical xyz, wall distance, inlet distance
MODES = ['plain', 'fourier']


def descriptor(nodes, mode):
    assert mode in MODES
    nodes = np.asarray(nodes)
    assert nodes.dtype == np.float32 and nodes.ndim == 2 and nodes.shape[1] == 22 and 1 <= len(nodes) <= 8224
    assert np.isfinite(nodes).all()
    if mode == 'plain':
        extra = np.zeros((len(nodes), 60), dtype=np.float32)
    else:
        angles = nodes[:, CHANNELS].astype(np.float64)[:, :, None]*(2*np.pi*np.array(FREQUENCIES))[None, None]
        extra = np.concatenate([np.sin(angles).reshape(len(nodes), -1), np.cos(angles).reshape(len(nodes), -1)], axis=1).astype(np.float32)
    return np.column_stack([nodes.astype(np.float32), extra])


class SpatialResponse(torch.nn.Module):
    def __init__(self, base_record, mode='fourier', hidden=128):
        super().__init__(); assert mode in MODES and 8 <= hidden <= 128
        self.base = original.load_model(base_record).requires_grad_(False)
        self.mode = mode; self.hidden = hidden
        self.fingerprint = hashlib.sha256(json.dumps(base_record, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
        self.flow_decoder = Mlp(self.base.hidden+82, hidden, 24, False)
        self.pressure_decoder = Mlp(2*self.base.hidden+90, hidden, 12, False)

    def zero_response(self):
        with torch.no_grad():
            for decoder in [self.flow_decoder, self.pressure_decoder]:
                decoder.layers[-1].weight.zero_(); decoder.layers[-1].bias.zero_()

    def context(self, graph):
        # Ordinary no_grad tensors can be saved for residual-head backward.
        # Nothing here depends on query histories or reference field labels.
        n = graph['n']; ports = graph['outlet_slots']; index = graph['port_edge_index']
        assert 1 <= n <= 8192 and 1 <= ports <= 31
        with torch.no_grad():
            latent = self.base.geometry(graph['nodes'], graph['attributes'], graph['index'])
            pairs = graph['index'][index]
            original_pair = torch.cat([latent[pairs[:, 1]], latent[pairs[:, 0]], graph['attributes'][index]], dim=1)
            flow_base = self.base.flow_decoder(latent[:n]).reshape(n, 6, 4)
            pressure_base = self.base.pressure_decoder(original_pair).reshape(n, ports, 3, 4)
            local = torch.from_numpy(descriptor(graph['nodes'].numpy(), self.mode))
            flow_input = torch.cat([latent[:n], local[:n]], dim=1)
            pressure_input = torch.cat([flow_input[pairs[:, 1]], latent[pairs[:, 0]], graph['attributes'][index]], dim=1)
        assert all(torch.isfinite(x).all() for x in [flow_base, pressure_base, flow_input, pressure_input])
        return {'schema': SCHEMA, 'base_fingerprint': self.fingerprint, 'mode': self.mode, 'n': n, 'outlets': ports,
                'flow_base': flow_base, 'pressure_base': pressure_base, 'flow_input': flow_input, 'pressure_input': pressure_input}

    def kernels(self, context):
        assert context['schema'] == SCHEMA and context['base_fingerprint'] == self.fingerprint and context['mode'] == self.mode
        n = context['n']; ports = context['outlets']
        assert 1 <= n <= 8192 and 1 <= ports <= 31
        assert context['flow_input'].shape == (n, self.base.hidden+82)
        assert context['pressure_input'].shape == (n*ports, 2*self.base.hidden+90)
        assert context['flow_base'].shape == (n, 6, 4) and context['pressure_base'].shape == (n, ports, 3, 4)
        flow = context['flow_base']+self.flow_decoder(context['flow_input']).reshape(n, 6, 4)
        pressure = context['pressure_base']+self.pressure_decoder(context['pressure_input']).reshape(n, ports, 3, 4)
        return flow, pressure

    def forward(self, context, flow, pressure):
        return original.contract(*self.kernels(context), flow, pressure)

    def export(self):
        return {'schema': SCHEMA, 'feature_mode': self.mode, 'frequencies': list(FREQUENCIES), 'channels': list(CHANNELS),
                'descriptor_convention': 'raw_22_then_sin_channel_major_frequency_then_cos; f64_from_f32_nodes_then_f32',
                'base': self.base.export(), 'hidden': self.hidden, 'flow_decoder': self.flow_decoder.export(),
                'pressure_decoder': self.pressure_decoder.export()}


def load_model(record):
    assert record['schema'] == SCHEMA and record['feature_mode'] in MODES
    assert record['frequencies'] == FREQUENCIES and record['channels'] == CHANNELS
    assert record['descriptor_convention'] == 'raw_22_then_sin_channel_major_frequency_then_cos; f64_from_f32_nodes_then_f32'
    model = SpatialResponse(record['base'], record['feature_mode'], record['hidden'])
    original.load_mlp(model.flow_decoder, record['flow_decoder'])
    original.load_mlp(model.pressure_decoder, record['pressure_decoder'])
    assert model.export() == record
    return model.eval()
