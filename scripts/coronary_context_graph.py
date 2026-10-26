#!/usr/bin/env python3
"""Bounded geometry-only return messages for coronary boundary anchors.

The return path carries latent features, not measured interior fields, predicted
port flow, or circulation feedback. Port distance gradients retain their original
meaning (away from that port at the interior endpoint) in either edge direction.
"""
import numpy as np


def configuration(norm):
    value = norm.get('boundary_context', {'mode': 'send_only'})
    assert type(value) is dict
    if value.get('mode') == 'send_only':
        assert set(value) == {'mode'}
        return 0
    assert value.get('mode') == 'local_return'
    assert set(value) == {'mode', 'return_neighbors'}
    count = value['return_neighbors']
    assert type(count) is int and 1 <= count <= 1024
    return count


def edges(distances, norm):
    """Return anchor-to-interior edges and optional nearest-geodesic returns.

    Distances are geometry only; ties resolve by the stable sampled node index.
    The outgoing path is unchanged. Each anchor receives at most 1,024 messages,
    preserving the native inference indegree bound even on an 8,192-node sample.
    """
    distances = np.asarray(distances)
    assert distances.ndim == 2 and np.issubdtype(distances.dtype, np.floating)
    n, ports = distances.shape
    assert 1 <= n <= 8192 and 1 <= ports <= 32
    assert np.isfinite(distances).all() and np.all(distances > 0)
    count = configuration(norm)
    forward = np.column_stack([np.repeat(np.arange(n, n+ports), n),
                               np.tile(np.arange(n), ports)])
    if count == 0:
        return forward
    returned = []
    for port in range(ports):
        ids = np.lexsort((np.arange(n), distances[:, port]))[:min(count, n)]
        returned.append(np.column_stack([ids, np.full(len(ids), n+port)]))
    return np.concatenate([forward, *returned]).astype(np.int64)


def descriptors(pairs, n, distances, directions, position_scale):
    """Append the same local port descriptors to forward and return edges."""
    extra = np.zeros((len(pairs), 4), dtype=np.float32)
    for mask, anchor, interior in [(pairs[:, 0] >= n, 0, 1),
                                  (pairs[:, 1] >= n, 1, 0)]:
        port = pairs[mask, anchor]-n
        node = pairs[mask, interior]
        assert np.all((node >= 0) & (node < n))
        extra[mask, 0] = distances[node, port]*.01/position_scale
        extra[mask, 1:] = directions[node, port]
    return extra
