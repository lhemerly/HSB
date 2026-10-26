#!/usr/bin/env python3
"""Geometry-conditioned response kernels; research contract, not native API.

Geometry is encoded once. Inlet speed/its signed square and gauge-invariant
outlet pressure histories contract with spatial kernels for every phase. No
target, region label, interior state, phase index or case ID is an input.
"""
import numpy as np
import torch

import train_coronary_boundary as pipeline
from train_pulsatile_meshgraphnet import Mlp

SCHEMA = 'hemo-coronary-response-operator-v1'
FLOW_BASIS = 'q_lag_0_1_2_then_q_abs_q_lag_0_1_2'


def prepare_graph(case, norm):
    graph = pipeline.graph(case, norm)
    assert graph['static'].shape[1] == 21 and graph['attributes'].shape[1] == 8
    assert norm.get('boundary_context', {'mode': 'send_only'}) == {'mode': 'send_only'}
    dt = case['geometry']['source_step_interval']/norm['source_dt_scale']
    assert np.isfinite(dt) and dt > 0
    nodes = np.column_stack([graph['static'], np.full(len(graph['static']), dt)]).astype(np.float32)
    n = graph['n']; outlets = np.asarray(case['outlets'])
    assert 1 <= n <= 8192 and 1 <= len(outlets) <= 31
    # Store kernels in [interior, outlet, history, channel] order, independent
    # of the graph's edge ordering. Exactly one anchor edge per pair is needed.
    pairs = graph['edges']
    selected = np.flatnonzero((pairs[:, 1] < n) & np.isin(pairs[:, 0]-n, outlets))
    slot = np.full(graph['ports'], -1, dtype=np.int64); slot[outlets] = np.arange(len(outlets))
    ids = pairs[selected, 1]*len(outlets) + slot[pairs[selected, 0]-n]
    order = np.argsort(ids, kind='stable')
    np.testing.assert_array_equal(ids[order], np.arange(n*len(outlets)))
    selected = selected[order]
    graph.update(nodes=torch.from_numpy(nodes), port_edge_index=torch.from_numpy(selected),
                 outlet_slots=len(outlets))
    return graph


def conditions(case, norm):
    assert norm['pressure_gauge_mode'] == 'time_dependent_offset_invariant'
    indices = np.asarray(case['frames'])
    assert len(indices) > 0 and indices.min() >= 2
    q = np.column_stack([case['speed'][indices-lag]/norm['velocity_scale'] for lag in range(3)])
    p = np.stack([(case['outlet_pressure'][indices-lag]-case['p_ref'][indices-lag, None])/
                  norm['pressure_scale'] for lag in range(3)], axis=2)
    flow = np.column_stack([q, q*np.abs(q)])
    assert np.isfinite(flow).all() and np.isfinite(p).all()
    return torch.from_numpy(flow.astype(np.float32)), torch.from_numpy(p.astype(np.float32))


def contract(flow_kernel, pressure_kernel, flow, pressure):
    assert flow_kernel.ndim == 3 and pressure_kernel.ndim == 4
    n = len(flow_kernel); outlets = pressure_kernel.shape[1]
    assert flow_kernel.shape == (n, 6, 4) and pressure_kernel.shape == (n, outlets, 3, 4)
    assert flow.ndim == 2 and flow.shape[1] == 6
    assert pressure.shape == (len(flow), outlets, 3)
    result = torch.einsum('nkc,tk->tnc', flow_kernel, flow)
    return result + torch.einsum('njlc,tjl->tnc', pressure_kernel, pressure)


class ResponseModel(torch.nn.Module):
    def __init__(self, hidden=64, processors=4):
        super().__init__()
        assert 8 <= hidden <= 64 and 1 <= processors <= 8
        self.hidden = hidden
        self.geometry = pipeline.Model(hidden, processors, 22, 8)
        self.geometry.decoder = Mlp(hidden, hidden, hidden, False)
        self.flow_decoder = Mlp(hidden, hidden, 24, False)
        self.pressure_decoder = Mlp(2*hidden+8, hidden, 12, False)

    def zero_response(self):
        with torch.no_grad():
            for decoder in [self.flow_decoder, self.pressure_decoder]:
                decoder.layers[-1].weight.zero_(); decoder.layers[-1].bias.zero_()

    def kernels(self, graph):
        latent = self.geometry(graph['nodes'], graph['attributes'], graph['index'])
        n = graph['n']; selected = graph['port_edge_index']; pairs = graph['index'][selected]
        flow = self.flow_decoder(latent[:n]).reshape(n, 6, 4)
        features = torch.cat([latent[pairs[:, 1]], latent[pairs[:, 0]], graph['attributes'][selected]], dim=1)
        pressure = self.pressure_decoder(features).reshape(n, graph['outlet_slots'], 3, 4)
        return flow, pressure

    def forward(self, graph, flow, pressure):
        return contract(*self.kernels(graph), flow, pressure)

    def export(self):
        return {'schema': SCHEMA, 'flow_basis': FLOW_BASIS, 'history_samples': 3,
                'pressure_gauge_mode': 'time_dependent_offset_invariant',
                'geometry': self.geometry.export(), 'flow_decoder': self.flow_decoder.export(),
                'pressure_decoder': self.pressure_decoder.export()}


def load_mlp(mlp, record):
    assert len(mlp.layers) == len(record['layers'])
    with torch.no_grad():
        for layer, value in zip(mlp.layers, record['layers'], strict=True):
            w = value['weight']
            assert (w['rows'], w['columns']) == (layer.in_features, layer.out_features)
            layer.weight.copy_(torch.tensor(w['values'], dtype=torch.float32).reshape(w['rows'], w['columns']).T)
            layer.bias.copy_(torch.tensor(value['bias'], dtype=torch.float32))
        if mlp.norm is None:
            assert record['normalization'] is None
        else:
            assert record['normalization']['epsilon'] == mlp.norm.eps
            mlp.norm.weight.copy_(torch.tensor(record['normalization']['weight']))
            mlp.norm.bias.copy_(torch.tensor(record['normalization']['bias']))


def load_model(record):
    assert record['schema'] == SCHEMA and record['flow_basis'] == FLOW_BASIS
    assert record['history_samples'] == 3 and record['pressure_gauge_mode'] == 'time_dependent_offset_invariant'
    geometry = record['geometry']
    assert geometry['edge_names'] == ['mesh_and_boundary'] and len(geometry['edge_encoders']) == 1
    model = ResponseModel(geometry['latent_width'], len(geometry['processors']))
    pairs = [(model.geometry.node_encoder, geometry['node_encoder']),
             (model.geometry.edge_encoder, geometry['edge_encoders'][0]),
             (model.geometry.decoder, geometry['decoder']),
             (model.flow_decoder, record['flow_decoder']), (model.pressure_decoder, record['pressure_decoder'])]
    for e, n, p in zip(model.geometry.edge_updates, model.geometry.node_updates, geometry['processors'], strict=True):
        assert len(p['edges']) == 1
        pairs += [(e, p['edges'][0]), (n, p['nodes'])]
    for mlp, value in pairs:
        load_mlp(mlp, value)
    assert model.export() == record, 'response operator roundtrip changed coefficients or metadata'
    return model.eval()


def physical(raw, case, norm):
    result = raw.astype(np.float64)*np.array([norm['velocity_scale']]*3+[norm['pressure_scale']])
    result[:, :, 3] += case['p_base'][case['frames']]
    assert np.isfinite(result).all()
    return result


def predict(model, case, norm):
    model.eval()
    with torch.inference_mode():
        raw = model(case['response_graph'], *conditions(case, norm)).numpy()
    return physical(raw, case, norm)
