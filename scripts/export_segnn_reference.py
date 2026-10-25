#!/usr/bin/env python3
"""Export the reviewed FIMH 2023 SEGNN for native inference parity.

Run in the isolated reference environment; this is validation tooling, not an API
dependency. Never executes the upstream training entry point or unpickles objects.
Assets remain external. Outputs are exclusive-create to preserve prior evidence.
"""
import argparse
import hashlib
import importlib.metadata
import json
from pathlib import Path
import subprocess
import sys
import time
import warnings

import h5py
import numpy as np
import torch
from e3nn.o3 import Irreps
from torch_cluster import knn
from torch_geometric.data import Data
from torch_geometric.utils import to_undirected

COMMIT = "9fe4e852fb1ae174b4a9861a42a6291ec569710f"
WEIGHTS_SHA = "b9540e1bec63c2c58944220b6a1e291e68e44927f6e3d2597aea24fbfbf4bf2a"
DATA_SHA = "7c6b6d2f33b0a9036704bc4555daf76199e01fff10835c61027d4e416dc2c7ad"
SCHEMA = "segnn-hemodynamics-fimh2023-per-case-v1"


def sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save_json(path, obj):
    with path.open("x") as stream:
        json.dump(obj, stream, allow_nan=False, separators=(",", ":"))
        stream.write("\n")


def export_tp(layer):
    ni, no = layer.irreps_in1.dim, layer.irreps_out.dim
    eye = torch.eye(ni)
    matrices = []
    for channel in range(4):
        attr = torch.zeros(ni, 4)
        attr[:, channel] = 1
        matrices.append((layer.tp(eye, attr) / layer.sqrt_k_correction).detach())
    bias = torch.zeros(no)
    if layer.biases is not None:
        bias[layer.bias_idx] = layer.biases.detach()
    # Independently exercise the expanded bilinear map on non-basis inputs.
    x, attr = torch.randn(29, ni), torch.randn(29, 4)
    dense = sum(x @ matrix * attr[:, c:c+1] for c, matrix in enumerate(matrices)) + bias
    original = layer.forward_tp_rescale_bias(x, attr)
    torch.testing.assert_close(dense, original, atol=8e-6, rtol=8e-6)
    gate = None
    if hasattr(layer, "gate"):
        gate = {
            "scalar_factor": layer.gate.act_scalars.acts[0].cst,
            "gate_factor": layer.gate.act_gates.acts[0].cst,
        }
    return {"input": ni, "output": no,
            "matrices": [m.flatten().tolist() for m in matrices],
            "bias": bias.tolist(), "gate": gate}


def export_norm(layer):
    if layer is None:
        return None
    # Upstream main.py:assessment_loop intentionally does NOT call eval() for
    # SEGNN. Single-case training-mode BatchNorm uses per-case statistics. Running
    # buffers are updated upstream but never contribute to the returned output.
    assert layer.training and not layer.instance and layer.affine
    assert layer.reduce == "mean" and layer.normalization == "component"
    weight = torch.cat((layer.weight[:12], layer.weight[12:].repeat_interleave(3)))
    bias = torch.cat((layer.bias, torch.zeros(12)))
    x = torch.randn(29, 24)
    scalars, vectors = x[:, :12], x[:, 12:].reshape(29, 4, 3)
    centered = scalars - scalars.mean(0, keepdim=True)
    scalar_var = centered.square().mean(0, keepdim=True)
    vector_var = vectors.square().mean(2, keepdim=True).mean(0, keepdim=True)
    normalized = torch.cat((centered * (scalar_var + layer.eps).pow(-0.5),
                            (vectors * (vector_var + layer.eps).pow(-0.5)).reshape(29, 12)), 1)
    torch.testing.assert_close(normalized * weight + bias, layer(x), atol=1e-6, rtol=1e-6)
    return {"weight": weight.tolist(), "bias": bias.tolist(), "epsilon": layer.eps}


def model_record(model):
    layers = []
    for layer in model.layers:
        record = {key: export_tp(getattr(layer, key)) for key in
                  ("message_layer_1", "message_layer_2", "update_layer_1", "update_layer_2", "dim_adapt_layer")}
        record.update({key: export_norm(getattr(layer, key)) for key in ("feature_norm", "message_norm")})
        layers.append(record)
    return {"schema": SCHEMA, "checkpoint_sha256": WEIGHTS_SHA, "upstream_commit": COMMIT,
            "units": "unspecified_source_units", "embedding": export_tp(model.embedding_layer),
            "layers": layers, "ambient": [export_tp(layer) for layer in model.ambient_layers]}


def synthetic_case():
    i = torch.arange(40, dtype=torch.float32)
    pos = torch.stack((0.03 * i, 0.02 * torch.sin(i), 0.01 * torch.cos(i)), 1)
    data = Data(pos=pos)
    vertices = pos
    for scale, indices in enumerate((torch.arange(40), torch.tensor([0, 7, 15, 23, 31, 39]), torch.tensor([0, 3, 5]))):
        cluster = knn(vertices[indices], vertices, k=1)[1]
        vertices = vertices[indices]
        n = len(vertices)
        edges = torch.tensor([(a, b) for a in range(n) for b in range(n) if a != b]).T
        data[f"scale{scale}_sample_index"] = indices
        data[f"scale{scale}_cluster_map"] = cluster
        data[f"scale{scale}_edge_index"] = edges
    boundaries = (torch.tensor([0, 1]), torch.arange(0, 40, 3), torch.tensor([38, 39]))
    data.x = torch.cat([pos[b[knn(pos[b], pos, k=1)[1]]] - pos for b in boundaries], 1)
    return data, None


def dataset_case(path, key, pooling):
    with h5py.File(path, "r") as file:
        group = file[key]
        data = Data(pos=torch.from_numpy(group["pos_tets"][:]))
        truth = torch.from_numpy(group["velocity"][:])
        tets = torch.from_numpy(group["tets"][:]).T.long()
        # Preserve the released four-edge tetrahedral contract (not all six edges).
        data.edge_index = to_undirected(torch.cat((tets[0:2], tets[1:3], tets[2:4], tets[0:4:3]), 1))
        data = pooling(data)
        features = []
        for name in ("inlet_idcs", "lumen_wall_idcs", "outlets_idcs"):
            ids = torch.from_numpy(group[name][:]).long()
            nearest = ids[knn(data.pos[ids], data.pos, k=1)[1]]
            features.append(data.pos[nearest] - data.pos)
        data.x = torch.cat(features, 1)
        return data, truth


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", type=Path, required=True)
    parser.add_argument("--assets", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--sample", default="synthetic")
    args = parser.parse_args()
    commit = subprocess.check_output(["git", "-C", str(args.upstream), "rev-parse", "HEAD"], text=True).strip()
    assert commit == COMMIT
    assert not subprocess.check_output(["git", "-C", str(args.upstream), "status", "--porcelain"], text=True)
    assert sha(args.assets / "neural_network_weights.pt") == WEIGHTS_SHA
    assert sha(args.assets / "lumen_tiny.hdf5") == DATA_SHA
    args.output.mkdir(parents=True, exist_ok=False)
    sys.path.insert(0, str(args.upstream.resolve()))
    from nn.models.segnn import SEGNN
    from segnn.balanced_irreps import BalancedIrreps
    from transforms.pooling_cluster_sampling import PoolingClusterSampling
    torch.set_num_threads(4)
    torch.manual_seed(20261025)
    warnings.filterwarnings("ignore", message="The TorchScript type system")
    model = SEGNN(Irreps("3x1o"), BalancedIrreps(1, 24), Irreps("1x1o"),
                  Irreps.spherical_harmonics(1), Irreps.spherical_harmonics(1), Irreps("1x0e"))
    model.load_state_dict(torch.load(args.assets / "neural_network_weights.pt", map_location="cpu", weights_only=True), strict=True)
    model.train()  # Released SEGNN assessment semantics: per-case statistics.
    with torch.inference_mode():
        save_json(args.output / "model.json", model_record(model))
        torch.manual_seed(20261025)  # Keep FPS independent of basis-export checks.
        started = time.perf_counter()
        if args.sample == "synthetic":
            data, truth = synthetic_case()
        else:
            data, truth = dataset_case(args.assets / "lumen_tiny.hdf5", args.sample,
                PoolingClusterSampling((1., .04, .1), (None, .0568, .1372)))
        preprocessing = time.perf_counter() - started
        pos, scales = data.pos, []
        for i in range(3):
            if i:
                pos = pos[data[f"scale{i}_sample_index"].long()]
            scales.append({"positions": pos.tolist(), "edges": data[f"scale{i}_edge_index"].T.tolist(),
                           "cluster": data[f"scale{i}_cluster_map"].tolist() if i else None})
        save_json(args.output / "graph.json", {"schema": SCHEMA, "units": "unspecified_source_units",
                                              "features": data.x.tolist(), "scales": scales})
        trace = []
        def capture(name):
            def hook(_module, _input, output):
                path = args.output / f"{name}.f32"
                with path.open("xb") as stream:
                    stream.write(output.detach().contiguous().numpy().astype("<f4").tobytes())
                trace.append({"name": name, "shape": list(output.shape), "sha256": sha(path)})
            return hook
        handles = [model.embedding_layer.register_forward_hook(capture("embedding"))]
        handles += [layer.register_forward_hook(capture(f"layer{i}")) for i, layer in enumerate(model.layers)]
        handles += [layer.register_forward_hook(capture(f"ambient{i}")) for i, layer in enumerate(model.ambient_layers)]
        started = time.perf_counter()
        prediction = model(data.clone())
        traced_time = time.perf_counter() - started
        for handle in handles:
            handle.remove()
        started = time.perf_counter()
        prediction_again = model(data.clone())
        inference_time = time.perf_counter() - started
        torch.testing.assert_close(prediction, prediction_again, atol=0, rtol=0)
        error = None
        if truth is not None:
            error = {"relative_l2": float(torch.linalg.norm(prediction-truth) / torch.linalg.norm(truth)),
                     "mean_vector_error_source_units": float((prediction-truth).norm(dim=1).mean()),
                     "max_vector_error_source_units": float((prediction-truth).norm(dim=1).max())}
            with (args.output / "truth.f32").open("xb") as stream:
                stream.write(truth.numpy().astype("<f4").tobytes())
        save_json(args.output / "reference.json", {
            "schema": SCHEMA, "checkpoint_sha256": WEIGHTS_SHA, "dataset_sha256": DATA_SHA,
            "upstream_commit": COMMIT, "sample": args.sample, "seed": 20261025,
            "data_kind": "procedural_operator_fixture" if truth is None else "released_synthetic_coronary_CFD",
            "held_out_status": "not_verified_for_released_checkpoint", "units": "unspecified_source_units",
            "normalization": "per_case_statistics_with_frozen_affine_parameters",
            "preprocessing_seconds": preprocessing, "inference_seconds": inference_time,
            "traced_inference_including_file_io_seconds": traced_time, "torch_threads": torch.get_num_threads(),
            "trace": trace, "cfd_error": error,
            "packages": {p: importlib.metadata.version(p) for p in
                         ("torch", "e3nn", "torch-geometric", "torch-scatter", "torch-cluster", "numpy", "h5py")},
            "files": {p.name: sha(p) for p in args.output.iterdir() if p.is_file()}})
        print(json.dumps({"sample": args.sample, "nodes": len(data.x), "seconds": inference_time, "cfd_error": error}))


if __name__ == "__main__":
    main()
