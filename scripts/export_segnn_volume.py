#!/usr/bin/env python3
"""Export a tetrahedral case and explicit-start reference preprocessing, plus model traces."""
import argparse
import importlib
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
from torch_cluster import fps

from export_segnn_reference import (COMMIT, DATA_SHA, WEIGHTS_SHA, SCHEMA,
                                    dataset_case, model_record, save_json, sha)

PROFILE = "segnn-cpu-f32-nanoflann132-explicit-fps-v1"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--upstream", type=Path, required=True)
    parser.add_argument("--assets", type=Path, required=True)
    parser.add_argument("--sample", choices=["sample-0018", "sample-0019"], required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    assert subprocess.check_output(["git", "-C", str(args.upstream), "rev-parse", "HEAD"], text=True).strip() == COMMIT
    assert not subprocess.check_output(["git", "-C", str(args.upstream), "status", "--porcelain"], text=True)
    assert sha(args.assets / "lumen_tiny.hdf5") == DATA_SHA
    assert sha(args.assets / "neural_network_weights.pt") == WEIGHTS_SHA
    args.output.mkdir()
    sys.path.insert(0, str(args.upstream.resolve()))
    module = importlib.import_module("transforms.pooling_cluster_sampling")
    # The CPU extension uses libc rand(), not torch.manual_seed(), when true.
    # Explicit first-index zero removes process-global random state and matches
    # native [0,0]. The released edge/tree/cluster operators otherwise stay intact.
    module.fps = lambda vertices, ratio: fps(vertices, ratio=ratio, random_start=False)
    from nn.models.segnn import SEGNN
    from segnn.balanced_irreps import BalancedIrreps
    torch.set_num_threads(4)
    torch.manual_seed(20261025)
    warnings.filterwarnings("ignore", message="The TorchScript type system")
    with h5py.File(args.assets / "lumen_tiny.hdf5") as file:
        group = file[args.sample]
        volume = {"schema": "segnn-tetrahedral-source-volume-v1", "units": "unspecified_source_units",
                  "positions": group["pos_tets"][:].tolist(), "tetrahedra": group["tets"][:].tolist(),
                  "boundaries": {field: group[key][:].tolist() for field, key in
                                 [("inlet", "inlet_idcs"), ("wall", "lumen_wall_idcs"), ("outlets", "outlets_idcs")]}}
    save_json(args.output / "volume.json", volume)
    del volume
    started = time.perf_counter()
    data, truth = dataset_case(args.assets / "lumen_tiny.hdf5", args.sample,
                              module.PoolingClusterSampling((1., .04, .1), (None, .0568, .1372)))
    preprocessing_seconds = time.perf_counter() - started
    positions, scales = data.pos, []
    for i in range(3):
        if i:
            positions = positions[data[f"scale{i}_sample_index"].long()]
        scales.append({"positions": positions.tolist(), "edges": data[f"scale{i}_edge_index"].T.tolist(),
                       "cluster": data[f"scale{i}_cluster_map"].tolist() if i else None})
    save_json(args.output / "graph.json", {"schema": SCHEMA, "units": "unspecified_source_units",
                                          "features": data.x.tolist(), "scales": scales})
    save_json(args.output / "preprocessing.json", {
        "profile": PROFILE, "options": {"first_samples": [0, 0]},
        "sample_indices": [data[f"scale{i}_sample_index"].tolist() for i in [1, 2]],
        "reference_preprocessing_seconds": preprocessing_seconds,
        "timing_scope": "Released Python transform and boundary feature construction; no native volume validation or JSON IO.",
        "radius_selection": "Installed torch-cluster CPU nanoflann traversal, max32, ignore_same_index=True",
        "fps": "Installed torch-cluster CPU fps with random_start=False, then sorted indices",
        "sample": args.sample, "dataset_sha256": DATA_SHA, "upstream_commit": COMMIT,
    })
    model = SEGNN(Irreps("3x1o"), BalancedIrreps(1, 24), Irreps("1x1o"),
                  Irreps.spherical_harmonics(1), Irreps.spherical_harmonics(1), Irreps("1x0e"))
    model.load_state_dict(torch.load(args.assets / "neural_network_weights.pt", map_location="cpu", weights_only=True), strict=True)
    model.train()
    with torch.inference_mode():
        save_json(args.output / "model.json", model_record(model))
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
        traced_seconds = time.perf_counter() - started
        for handle in handles:
            handle.remove()
        started = time.perf_counter()
        repeated = model(data.clone())
        inference_seconds = time.perf_counter() - started
        torch.testing.assert_close(prediction, repeated, atol=0, rtol=0)
        error = {"relative_l2": float(torch.linalg.norm(prediction-truth) / torch.linalg.norm(truth)),
                 "mean_vector_error_source_units": float((prediction-truth).norm(dim=1).mean()),
                 "max_vector_error_source_units": float((prediction-truth).norm(dim=1).max())}
        with (args.output / "truth.f32").open("xb") as stream:
            stream.write(truth.numpy().astype("<f4").tobytes())
        save_json(args.output / "reference.json", {
            "schema": SCHEMA, "checkpoint_sha256": WEIGHTS_SHA, "dataset_sha256": DATA_SHA,
            "upstream_commit": COMMIT, "sample": args.sample, "seed": 20261025,
            "preprocessing_profile": PROFILE, "fps_initial_samples": [0, 0],
            "data_kind": "released_synthetic_coronary_CFD",
            "held_out_status": "not_verified_for_released_checkpoint", "units": "unspecified_source_units",
            "normalization": "per_case_statistics_with_frozen_affine_parameters",
            "preprocessing_seconds": preprocessing_seconds, "inference_seconds": inference_seconds,
            "traced_inference_including_file_io_seconds": traced_seconds, "torch_threads": torch.get_num_threads(),
            "trace": trace, "cfd_error": error,
            "packages": {p: importlib.metadata.version(p) for p in
                         ("torch", "e3nn", "torch-geometric", "torch-scatter", "torch-cluster", "numpy", "h5py")},
            "files": {p.name: sha(p) for p in args.output.iterdir() if p.is_file()}})
    print(json.dumps({"sample": args.sample, "preprocessing_seconds": preprocessing_seconds,
                      "cfd_error": error, "scale_sizes": [[len(s["positions"]), len(s["edges"])] for s in scales]}))


if __name__ == "__main__":
    main()
