#!/usr/bin/env python3
"""Trainable spatial velocity kernels with an immutable pressure response."""
import copy
import hashlib
import json

import torch

import coronary_response_operator as original
import coronary_spatial_response as spatial

SCHEMA = 'hemo-coronary-velocity-response-v1'


class VelocityResponse(torch.nn.Module):
    def __init__(self, reference):
        super().__init__()
        self.reference = spatial.load_model(reference).requires_grad_(False)
        self.fingerprint = hashlib.sha256(json.dumps(reference, sort_keys=True, separators=(',', ':')).encode()).hexdigest()
        self.flow_decoder = copy.deepcopy(self.reference.flow_decoder).requires_grad_(True)
        self.pressure_decoder = copy.deepcopy(self.reference.pressure_decoder).requires_grad_(True)

    def context(self, graph):
        with torch.no_grad():
            context = self.reference.context(graph)
            flow, pressure = self.reference.kernels(context)
        return {'schema': SCHEMA, 'reference_fingerprint': self.fingerprint, 'spatial': context,
                'fixed_flow_pressure': flow[..., 3:].clone(), 'fixed_outlet_pressure': pressure[..., 3:].clone()}

    def kernels(self, context):
        assert context['schema'] == SCHEMA and context['reference_fingerprint'] == self.fingerprint
        c = context['spatial']; n = c['n']; ports = c['outlets']
        assert c['schema'] == spatial.SCHEMA and c['base_fingerprint'] == self.reference.fingerprint and c['mode'] == self.reference.mode
        assert 1 <= n <= 8192 and 1 <= ports <= 31
        assert c['flow_input'].shape == (n, self.reference.base.hidden+82)
        assert c['pressure_input'].shape == (n*ports, 2*self.reference.base.hidden+90)
        assert c['flow_base'].shape == (n, 6, 4) and c['pressure_base'].shape == (n, ports, 3, 4)
        assert context['fixed_flow_pressure'].shape == (n, 6, 1)
        assert context['fixed_outlet_pressure'].shape == (n, ports, 3, 1)
        flow = c['flow_base']+self.flow_decoder(c['flow_input']).reshape(n, 6, 4)
        pressure = c['pressure_base']+self.pressure_decoder(c['pressure_input']).reshape(n, ports, 3, 4)
        # Retaining the original four-channel GEMM layout makes initialization
        # exact. Fourth output rows are unused, receive zero gradients and are
        # explicitly required to stay unchanged by the trainer and auditor.
        return (torch.cat([flow[..., :3], context['fixed_flow_pressure']], dim=-1),
                torch.cat([pressure[..., :3], context['fixed_outlet_pressure']], dim=-1))

    def forward(self, context, flow, pressure):
        return original.contract(*self.kernels(context), flow, pressure)

    def export(self):
        return {'schema': SCHEMA, 'reference': self.reference.export(),
                'flow_decoder': self.flow_decoder.export(), 'pressure_decoder': self.pressure_decoder.export()}


def load_model(record):
    assert record['schema'] == SCHEMA
    model = VelocityResponse(record['reference'])
    original.load_mlp(model.flow_decoder, record['flow_decoder'])
    original.load_mlp(model.pressure_decoder, record['pressure_decoder'])
    assert model.export() == record
    return model.eval()


def assert_frozen(model, reference):
    assert model.reference.export() == reference
    for name in ['flow_decoder', 'pressure_decoder']:
        decoder = getattr(model, name); baseline = getattr(model.reference, name)
        for key in ['weight', 'bias']:
            assert torch.equal(getattr(decoder.layers[-1], key)[3::4], getattr(baseline.layers[-1], key)[3::4])
