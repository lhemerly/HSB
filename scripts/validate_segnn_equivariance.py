#!/usr/bin/env python3
"""Check fixed-hierarchy SEGNN SE(3) equivariance against native baseline traces."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import subprocess

import numpy as np


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reference", type=Path, required=True)
    parser.add_argument("--baseline-cpu", type=Path, required=True)
    parser.add_argument("--baseline-gpu", type=Path, required=True)
    parser.add_argument("--binary", type=Path, required=True)
    parser.add_argument("--acceptance-snapshot", type=Path, required=True)
    parser.add_argument("--work-dir", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    snapshot = json.loads(args.acceptance_snapshot.read_text())
    assert snapshot["native_binary"]["sha256"] == sha(args.binary)
    reference = json.loads((args.reference / "reference.json").read_text())
    for name, expected in reference["files"].items():
        assert sha(args.reference / name) == expected, name
    args.work_dir.mkdir()
    axis = np.array([1., 2., 3.])
    axis /= np.linalg.norm(axis)
    angle = .731
    x, y, z = axis
    cross = np.array([[0, -z, y], [z, 0, -x], [-y, x, 0.]])
    rotation = (np.eye(3) * math.cos(angle)
                + (1 - math.cos(angle)) * np.outer(axis, axis)
                + math.sin(angle) * cross)
    translation = np.array([.25, -.5, .125])
    assert np.max(abs(rotation.T @ rotation - np.eye(3))) < 1e-14
    assert abs(np.linalg.det(rotation) - 1) < 1e-14
    graph = json.loads((args.reference / "graph.json").read_text())
    graph["features"] = (np.asarray(graph["features"]).reshape(-1, 3) @ rotation.T).astype("f4").reshape(-1, 9).tolist()
    for scale in graph["scales"]:
        scale["positions"] = (np.asarray(scale["positions"]) @ rotation.T + translation).astype("f4").tolist()
    rotated = args.work_dir / "rotated-graph.json"
    with rotated.open("x") as stream:
        json.dump(graph, stream, separators=(",", ":"), allow_nan=False)
        stream.write("\n")
    reports = []
    for backend, baseline in [("cpu", args.baseline_cpu), ("gpu", args.baseline_gpu)]:
        baseline_hash = sha(baseline / "native.json")
        attestations = []
        for path, expected_hash in snapshot["artifacts_sha256"].items():
            assert sha(path) == expected_hash, path
            artifact = json.loads(Path(path).read_text())
            if artifact.get("native_manifest_sha256") == baseline_hash:
                attestations.append(artifact)
        assert len(attestations) == 1 and attestations[0]["passed"]
        for stage in attestations[0]["stage_errors"]:
            assert sha(baseline / (stage["stage"] + ".f32")) == stage["native_sha256"]
        output = args.work_dir / backend
        command = [str(args.binary.resolve()), str(args.reference / "model.json"),
                   str(rotated), str(output), backend, "2"]
        log = args.work_dir / (backend + ".log")
        with log.open("x") as stream:
            subprocess.run(command, stdout=stream, stderr=subprocess.STDOUT, check=True)
        original_manifest = json.loads((baseline / "native.json").read_text())
        actual_manifest = json.loads((output / "native.json").read_text())
        assert original_manifest["schema"] == actual_manifest["schema"] == reference["schema"]
        assert original_manifest["trace"] == actual_manifest["trace"]
        assert actual_manifest["maximum_repeat_difference"] == 0.0
        checks = []
        for stage in original_manifest["trace"]:
            name, shape = stage["name"], stage["shape"]
            original = np.fromfile(baseline / (name + ".f32"), dtype="<f4").astype("f8").reshape(shape)
            expected = original.copy()
            if shape[1] == 3:
                expected = original @ rotation.T
            else:
                expected[:, 12:] = (original[:, 12:].reshape(-1, 3) @ rotation.T).reshape(-1, 12)
            actual = np.fromfile(output / (name + ".f32"), dtype="<f4").astype("f8").reshape(shape)
            error = actual - expected
            relative = np.linalg.norm(error) / np.linalg.norm(expected)
            peak = abs(error).max() / abs(expected).max()
            assert np.isfinite(actual).all() and relative <= 2e-4 and peak <= 5e-4, (backend, name, relative, peak)
            checks.append({"stage": name, "relative_l2": relative,
                           "maximum_error_over_expected_peak": peak,
                           "baseline_sha256": sha(baseline / (name + ".f32")),
                           "transformed_sha256": sha(output / (name + ".f32"))})
        reports.append({"backend": actual_manifest["backend"], "checks": checks,
                        "command": command, "log_sha256": sha(log),
                        "baseline_manifest_sha256": sha(baseline / "native.json"),
                        "transformed_manifest_sha256": sha(output / "native.json"),
                        "maximum_repeat_difference": actual_manifest["maximum_repeat_difference"]})
    report = {"passed": True,
              "scope": "SE(3) transformation on a procedural graph with fixed edge/cluster hierarchy. Operator equivariance, not preprocessing invariance or scientific accuracy.",
              "rotation": rotation.tolist(), "translation_source_units": translation.tolist(),
              "graph_sha256": sha(rotated), "model_sha256": sha(args.reference / "model.json"),
              "native_binary_sha256": sha(args.binary), "script_sha256": sha(__file__),
              "acceptance_snapshot_sha256": sha(args.acceptance_snapshot), "reports": reports}
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print("CPU/GPU equivariance passed for all 11 stages, including repeatability")


if __name__ == "__main__":
    main()
