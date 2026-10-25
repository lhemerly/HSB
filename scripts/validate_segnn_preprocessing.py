#!/usr/bin/env python3
"""Compare every native preprocessing tensor with the frozen Python reference."""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--native", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads((args.reference / "reference.json").read_text())
    for name, digest in manifest["files"].items():
        assert sha(args.reference / name) == digest, name
    reference = json.loads((args.reference / "graph.json").read_text())
    native = json.loads((args.native / "graph.json").read_text())
    a = json.loads((args.reference / "preprocessing.json").read_text())
    b = json.loads((args.native / "preprocessing.json").read_text())
    assert a["profile"] == b["profile"] == "segnn-cpu-f32-nanoflann132-explicit-fps-v1"
    assert a["options"] == b["options"] == {"first_samples": [0, 0]}
    assert reference["schema"] == native["schema"] == "segnn-hemodynamics-fimh2023-per-case-v1"
    assert reference["units"] == native["units"] == "unspecified_source_units"
    checks = []
    def compare(name, original, actual, dtype):
        original = np.asarray(original, dtype=dtype)
        actual = np.asarray(actual, dtype=dtype)
        assert original.shape == actual.shape, (name, original.shape, actual.shape)
        assert np.isfinite(actual).all()
        assert np.array_equal(original, actual), (name, int(np.count_nonzero(original != actual)))
        checks.append({"name": name, "shape": list(actual.shape), "dtype": dtype,
                       "exact": True, "canonical_bytes_sha256": hashlib.sha256(actual.tobytes()).hexdigest()})
    compare("features", reference["features"], native["features"], "<f4")
    assert len(reference["scales"]) == len(native["scales"]) == 3
    for i, (source, actual) in enumerate(zip(reference["scales"], native["scales"])):
        compare(f"scale{i}.positions", source["positions"], actual["positions"], "<f4")
        compare(f"scale{i}.edges", source["edges"], actual["edges"], "<u4")
        if i == 0:
            assert source["cluster"] is None and actual["cluster"] is None
        else:
            compare(f"scale{i}.cluster", source["cluster"], actual["cluster"], "<u4")
            compare(f"scale{i}.sample_indices", a["sample_indices"][i-1], b["sample_indices"][i-1], "<u4")
    report = {"passed": True, "sample": manifest["sample"], "profile": a["profile"],
              "options": a["options"], "checks": checks, "native": b,
              "reference_preprocessing": a,
              "reference_manifest_sha256": sha(args.reference / "reference.json"),
              "volume_sha256": sha(args.reference / "volume.json"),
              "native_graph_sha256": sha(args.native / "graph.json"),
              "native_manifest_sha256": sha(args.native / "preprocessing.json"),
              "acceptance": "Exact f32 values and integer arrays, including original node order, edge order and sample/cluster correspondence.",
              "scientific_acceptance": False, "physical_units_resolved": False}
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(json.dumps({"passed": True, "sample": manifest["sample"], "exact_tensors": len(checks),
                      "seconds": b["native_preprocessing_seconds"], "diagnostics": b["diagnostics"]}))


if __name__ == "__main__":
    main()
