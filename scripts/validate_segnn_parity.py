#!/usr/bin/env python3
"""Independent NumPy comparison of frozen Python and native full-stage traces."""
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
    reference = json.loads((args.reference / "reference.json").read_text())
    native = json.loads((args.native / "native.json").read_text())
    assert native["schema"] == reference["schema"] == "segnn-hemodynamics-fimh2023-per-case-v1"
    assert native["normalization"] == reference["normalization"] == "per_case_statistics_with_frozen_affine_parameters"
    for name, expected in reference["files"].items():
        assert sha(args.reference / name) == expected, name
    assert [(s["name"], s["shape"]) for s in native["trace"]] == [(s["name"], s["shape"]) for s in reference["trace"]]
    # The fixed, non-atomic tensor program must repeat identically with and
    # without intermediate readbacks; stage parity alone misses unwritten tails.
    assert len(native["inference_including_graph_upload_and_readback_seconds"]) >= 2
    assert native["maximum_repeat_difference"] == 0.0, native["maximum_repeat_difference"]
    errors = []
    for stage in reference["trace"]:
        name = stage["name"]
        source = np.fromfile(args.reference / f"{name}.f32", dtype="<f4").astype(np.float64)
        actual = np.fromfile(args.native / f"{name}.f32", dtype="<f4").astype(np.float64)
        assert source.size == actual.size == np.prod(stage["shape"])
        assert np.isfinite(source).all() and np.isfinite(actual).all()
        difference = np.abs(source-actual)
        relative_l2 = np.linalg.norm(source-actual) / max(np.linalg.norm(source), 1e-30)
        normalized_max = difference.max() / max(np.abs(source).max(), 1e-30)
        # Fixed acceptance for f32 operator/reduction ordering, not scientific accuracy.
        assert relative_l2 <= 2e-4, (name, relative_l2)
        assert normalized_max <= 5e-4, (name, normalized_max)
        errors.append({"stage": name, "shape": stage["shape"], "relative_l2": relative_l2,
                       "maximum_absolute_error": difference.max(), "maximum_error_over_reference_peak": normalized_max,
                       "native_sha256": sha(args.native / f"{name}.f32")})
    cfd = None
    truth_path = args.reference / "truth.f32"
    if truth_path.exists():
        truth = np.fromfile(truth_path, dtype="<f4").astype(np.float64).reshape(-1, 3)
        prediction = np.fromfile(args.native / "ambient1.f32", dtype="<f4").astype(np.float64).reshape(-1, 3)
        norms = np.linalg.norm(prediction-truth, axis=1)
        cfd = {"relative_l2": np.linalg.norm(prediction-truth) / np.linalg.norm(truth),
               "mean_vector_error_source_units": norms.mean(), "maximum_vector_error_source_units": norms.max()}
    report = {"passed": True, "schema":reference["schema"],"normalization":reference["normalization"],
              "sample":reference["sample"],"data_kind":reference["data_kind"],
              "held_out_status":reference["held_out_status"],"checkpoint_sha256":reference["checkpoint_sha256"],
              "dataset_sha256":reference["dataset_sha256"],"source_units":reference["units"],
              "stage_errors":errors,"native":native,"native_cfd_error":cfd,
              "python_cfd_error":reference["cfd_error"],
              "acceptance":{"relative_l2":2e-4,"maximum_error_over_reference_peak":5e-4,
                            "minimum_untraced_repeats":2,"maximum_repeat_difference":0.0},
              "reference_manifest_sha256":sha(args.reference / "reference.json"),
              "native_manifest_sha256":sha(args.native / "native.json")}
    with args.output.open("x") as stream:
        json.dump(report,stream,indent=2,allow_nan=False)
        stream.write("\n")
    print(json.dumps({"passed":True,"stages":len(errors),"output_relative_l2":errors[-1]["relative_l2"],
                      "cfd_error":cfd,"backend":native["backend"]}))


if __name__ == "__main__":
    main()
