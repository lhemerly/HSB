#!/usr/bin/env python3
"""Compare all normalized operator stages; this is not CFD or patient accuracy."""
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
    parser.add_argument("reference", type=Path)
    parser.add_argument("native", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    reference = json.loads((args.reference / "reference.json").read_text())
    native = json.loads((args.native / "native.json").read_text())
    assert native["schema"] == reference["schema"] == "meshgraphnets-encode-process-decode-normalized-v1"
    assert native["nodes"] == reference["nodes"]
    assert [(s["stage"], s["shape"]) for s in native["trace"]] == [(s["stage"], s["shape"]) for s in reference["trace"]]
    assert len(native["inference_including_graph_upload_readback_seconds"]) >= 2
    assert native["maximum_repeat_difference"] == 0.0
    errors = []
    for stage in reference["trace"]:
        assert sha(args.reference / stage["file"]) == stage["sha256"]
        source = np.fromfile(args.reference / stage["file"], dtype="<f4").astype(np.float64)
        actual = np.fromfile(args.native / stage["file"], dtype="<f4").astype(np.float64)
        assert source.size == actual.size == np.prod(stage["shape"])
        assert np.isfinite(source).all() and np.isfinite(actual).all()
        difference = np.abs(source-actual)
        relative_l2 = np.linalg.norm(source-actual) / max(np.linalg.norm(source), 1e-30)
        peak_error = difference.max() / max(np.abs(source).max(), 1e-30)
        # Predetermined f32 arithmetic tolerance, applied to EVERY element/stage.
        assert relative_l2 <= 2e-5, (stage["stage"], relative_l2)
        assert peak_error <= 5e-5, (stage["stage"], peak_error)
        assert np.all(difference <= 3e-5 + 2e-5*np.abs(source)), stage["stage"]
        errors.append({"stage":stage["stage"], "shape":stage["shape"],
                       "relative_l2":relative_l2, "maximum_absolute_error":difference.max(),
                       "maximum_error_over_reference_peak":peak_error,
                       "native_sha256":sha(args.native / stage["file"])})
    report = {"passed":True, "kind":reference["kind"], "nodes":reference["nodes"], "edges":reference["edges"],
              "native":native, "stage_errors":errors, "scientific_accuracy_evaluation":False,
              "acceptance":{"relative_l2":2e-5, "maximum_error_over_reference_peak":5e-5,
                            "per_element_absolute":3e-5, "per_element_relative":2e-5,
                            "minimum_untraced_repeats":2, "maximum_repeat_difference":0.0},
              "reference_manifest_sha256":sha(args.reference / "reference.json"),
              "native_manifest_sha256":sha(args.native / "native.json")}
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False); stream.write("\n")
    print(json.dumps({"passed":True,"stages":len(errors),"nodes":reference["nodes"],
                      "maximum_relative_l2":max(s["relative_l2"] for s in errors),
                      "maximum_absolute_error":max(s["maximum_absolute_error"] for s in errors),
                      "backend":native["backend"]}))


if __name__ == "__main__":
    main()
