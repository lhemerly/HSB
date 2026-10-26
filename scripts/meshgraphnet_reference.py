#!/usr/bin/env python3
"""Independent PyTorch equations for the Apache-2.0 DeepMind MGN core.

Authored deterministic coefficients and procedural 3D graphs, NOT trained weights
or a cardiovascular accuracy dataset. No upstream code is imported or executed.
Uses nn.Linear/LayerNorm and index_add_, independently of Rust's padded gather.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import torch

SCHEMA = "meshgraphnets-encode-process-decode-normalized-v1"


def matrix(value):
    return {"rows": value.shape[0], "columns": value.shape[1], "values": value.flatten().tolist()}


def tensor(record):
    return torch.tensor(record["values"], dtype=torch.float32).reshape(record["rows"], record["columns"])


def make_model():
    generator = torch.Generator().manual_seed(20261026)

    def mlp(input_width, output_width=16, normalized=True):
        widths = [input_width, 16, 16, output_width]
        layers = []
        for a, b in zip(widths, widths[1:]):
            layers.append({"weight": matrix(torch.randn(a, b, generator=generator) * (0.7 / a**0.5)),
                           "bias": (torch.randn(b, generator=generator) * 0.05).tolist()})
        norm = None
        if normalized:
            norm = {"weight": (0.8 + 0.4 * torch.rand(output_width, generator=generator)).tolist(),
                    "bias": (0.05 * torch.randn(output_width, generator=generator)).tolist(), "epsilon": 1e-5}
        return {"layers": layers, "normalization": norm}

    return {"schema": SCHEMA, "latent_width": 16, "edge_names": ["mesh", "context"],
            "node_encoder": mlp(12), "edge_encoders": [mlp(4), mlp(4)],
            "processors": [{"edges": [mlp(48), mlp(48)], "nodes": mlp(48)} for _ in range(3)],
            "decoder": mlp(16, 4, False)}


def make_graph(side):
    xyz = torch.cartesian_prod(*(torch.linspace(0, 1, side) for _ in range(3)))
    xyz = torch.cat([xyz, torch.tensor([[1.3, 0.7, -0.2]])])  # isolated node
    n = len(xyz)
    features = torch.cat([xyz, xyz.square(), torch.sin(xyz * 3.1), torch.cos(xyz * 2.7)], dim=1)
    edges = []
    for i in range(side):
        for j in range(side):
            for k in range(side):
                a = i * side**2 + j * side + k
                for valid, offset in [(i+1 < side, side**2), (j+1 < side, side), (k+1 < side, 1)]:
                    if valid:
                        edges.extend([[a, a+offset], [a+offset, a]])
    # Repeated and self edges are part of the multigraph, not silently removed.
    edges.extend([[0, 0], [0, 1], [0, 1]])
    context = [[a, (a+7) % (n-1)] for a in range(0, n-1, 2)]

    def edge_set(name, pairs):
        index = torch.tensor(pairs, dtype=torch.long)
        delta = xyz[index[:, 0]] - xyz[index[:, 1]]
        attrs = torch.cat([delta, torch.linalg.vector_norm(delta, dim=1, keepdim=True)], dim=1)
        return {"name": name, "edges": pairs, "features": matrix(attrs)}

    return {"schema": SCHEMA, "nodes": matrix(features),
            "edge_sets": [edge_set("mesh", edges), edge_set("context", context)]}


def evaluate(model, graph, emit):
    def mlp(record, x):
        for i, layer in enumerate(record["layers"]):
            weight = tensor(layer["weight"])
            linear = torch.nn.Linear(weight.shape[0], weight.shape[1])
            linear.weight.copy_(weight.T)
            linear.bias.copy_(torch.tensor(layer["bias"]))
            x = linear(x)
            if i+1 < len(record["layers"]):
                x = torch.relu(x)
        if record["normalization"] is not None:
            norm = record["normalization"]
            layer = torch.nn.LayerNorm(x.shape[1], eps=norm["epsilon"])
            layer.weight.copy_(torch.tensor(norm["weight"]))
            layer.bias.copy_(torch.tensor(norm["bias"]))
            x = layer(x)
        return x

    with torch.inference_mode():
        nodes = mlp(model["node_encoder"], tensor(graph["nodes"]))
        emit("node_encoding", nodes)
        edges = []
        for i, (enc, edge_set) in enumerate(zip(model["edge_encoders"], graph["edge_sets"], strict=True)):
            edges.append(mlp(enc, tensor(edge_set["features"])))
            emit({"edge_encoding": {"set": i}}, edges[-1])
        for step, processor in enumerate(model["processors"]):
            deltas, aggregates = [], []
            for i, (edge, edge_set, update) in enumerate(zip(edges, graph["edge_sets"], processor["edges"], strict=True)):
                index = torch.tensor(edge_set["edges"], dtype=torch.long)
                delta = mlp(update, torch.cat([nodes[index[:, 0]], nodes[index[:, 1]], edge], dim=1))
                aggregate = torch.zeros_like(nodes)
                aggregate.index_add_(0, index[:, 1], delta)
                deltas.append(delta)
                aggregates.append(aggregate)
                emit({"edge_delta": {"step": step, "set": i}}, delta)
            delta = mlp(processor["nodes"], torch.cat([nodes, *aggregates], dim=1))
            emit({"node_delta": {"step": step}}, delta)
            nodes = nodes + delta
            emit({"processed_nodes": {"step": step}}, nodes)
            for i in range(len(edges)):
                edges[i] = edges[i] + deltas[i]
                emit({"processed_edges": {"step": step, "set": i}}, edges[i])
        emit("decoded", mlp(model["decoder"], nodes))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="new directory")
    parser.add_argument("--side", type=int, default=3)
    parser.add_argument("--fixture", action="store_true", help="also embed small reference arrays in fixture.json")
    args = parser.parse_args()
    if not 2 <= args.side <= 41 or (args.fixture and args.side > 3):
        parser.error("side must be 2..41 and fixture side <=3")
    torch.set_num_threads(2)
    args.output.mkdir(parents=True, exist_ok=False)
    model, graph = make_model(), make_graph(args.side)
    for name, record in [("model", model), ("graph", graph)]:
        (args.output / f"{name}.json").write_text(json.dumps(record, separators=(",", ":")) + "\n")
    stages, embedded = [], []

    def emit(stage, value):
        name = f"stage-{len(stages):02}.f32"
        array = value.numpy().astype("<f4")
        (args.output / name).write_bytes(array.tobytes())
        stages.append({"stage": stage, "file": name, "shape": list(array.shape),
                       "sha256": hashlib.sha256(array.tobytes()).hexdigest()})
        if args.fixture:
            embedded.append({"stage": stage, "values": matrix(value)})

    evaluate(model, graph, emit)
    record = {"schema": SCHEMA, "kind": "procedural_3d_graph_authored_untrained_coefficients",
              "torch": torch.__version__, "numpy": np.__version__, "nodes": graph["nodes"]["rows"],
              "edges": [len(s["edges"]) for s in graph["edge_sets"]], "trace": stages}
    (args.output / "reference.json").write_text(json.dumps(record, indent=2) + "\n")
    if args.fixture:
        (args.output / "fixture.json").write_text(json.dumps({"model": model, "graph": graph, "trace": embedded}, separators=(",", ":")) + "\n")
    print(json.dumps({k: v for k, v in record.items() if k != "trace"}))


if __name__ == "__main__":
    main()
