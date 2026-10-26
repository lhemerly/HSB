#!/usr/bin/env python3
"""Inspect all pinned raw AneuG-Flow frames without inventing units or timestamps."""
import argparse
import hashlib
import json
from pathlib import Path
import platform
import time

import numpy as np
import torch

from fetch_aneug_assets import MANIFEST, verify

AXES = "xyz"
BLOOD_KEYS = ({f"{a}_coordinate" for a in AXES}
              | {f"{a}_velocity" for a in AXES}
              | {f"d{a}_velocity_d{b}" for a in AXES for b in AXES}
              | {f"dp_d{a}" for a in AXES}
              | {"dp_dt", "viscosity_lam", "absolute_pressure"})
WALL_KEYS = ({f"{a}_coordinate" for a in AXES}
             | {f"{a}_wall_shear" for a in AXES} | {"wall_shear"})


def sha(path):
    with Path(path).open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def admit(path, expected_keys):
    # Pinned bytes are verified before loading. No custom class allowlist or
    # unrestricted pickle fallback is used, even if upstream changes format.
    values = torch.load(path, map_location="cpu", weights_only=True, mmap=True)
    if type(values) is not dict or set(values) != expected_keys:
        raise ValueError("unexpected field dictionary")
    shapes = {tuple(v.shape) for v in values.values() if type(v) is torch.Tensor}
    if len(shapes) != 1 or any(type(v) is not torch.Tensor for v in values.values()):
        raise ValueError("field tensors must have equal shape")
    shape = next(iter(shapes))
    if len(shape) != 3 or shape[0] != 80 or not 0 < shape[1] <= 1_000_000 or shape[2] != 1:
        raise ValueError("unexpected reference dimensions")
    if any(v.dtype != torch.float32 or not v.is_contiguous() for v in values.values()):
        raise ValueError("expected contiguous float32 reference tensors")
    arrays = {k: v.numpy()[..., 0] for k, v in values.items()}
    stats = {}
    for name, array in arrays.items():
        low, high = float("inf"), float("-inf")
        for frame in array:
            if not np.isfinite(frame).all():
                raise ValueError(f"nonfinite reference field: {name}")
            low, high = min(low, float(frame.min())), max(high, float(frame.max()))
        stats[name] = {"minimum": low, "maximum": high}
    static = {a: bool(np.all(arrays[f"{a}_coordinate"] == arrays[f"{a}_coordinate"][0])) for a in AXES}
    return arrays, {"shape": list(shape), "dtype": "float32", "fields": stats,
                    "coordinates_identical_at_each_index_across_frames": static}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    if args.output.exists():
        raise FileExistsError(args.output)
    started = time.monotonic()
    torch.set_num_threads(4)
    manifest = json.loads(MANIFEST.read_text())
    hashes = {}
    for item in manifest["files"]:
        path = args.root / "assets" / item["path"]
        hashes[item["path"]] = verify(path, item)
    case = args.root / "assets" / "transient_data" / manifest["case"]
    blood, blood_report = admit(case / "blood_data.pt", BLOOD_KEYS)
    wall, wall_report = admit(case / "wall_data.pt", WALL_KEYS)
    frames = []
    # These are numerical comparisons against the paper's constitutive model,
    # conditional on interpreting the raw derivatives and viscosity as SI.
    # Nodal averaging can prevent exact agreement with a nonlinear cell law.
    for index in range(80):
        gradient = np.stack([blood[f"d{a}_velocity_d{b}"][index]
                             for a in AXES for b in AXES], axis=1).astype(np.float64).reshape(-1, 3, 3)
        twice_strain = gradient + gradient.transpose(0, 2, 1)
        shear_rate = np.sqrt(0.5 * np.square(twice_strain).sum(axis=(1, 2)))
        expected_mu = 0.00345 + (0.056 - 0.00345) * (1 + (3.313 * shear_rate)**2)**((0.3568 - 1)/2)
        supplied_mu = blood["viscosity_lam"][index].astype(np.float64)
        divergence = np.trace(gradient, axis1=1, axis2=2)
        velocity = np.stack([blood[f"{a}_velocity"][index] for a in AXES], axis=1).astype(np.float64)
        wss_vector = np.stack([wall[f"{a}_wall_shear"][index] for a in AXES], axis=1).astype(np.float64)
        wss_magnitude = wall["wall_shear"][index].astype(np.float64)
        pressure = blood["absolute_pressure"][index].astype(np.float64)
        frames.append({
            "snapshot_index": index,
            "velocity_norm_max_source_units": float(np.linalg.norm(velocity, axis=1).max()),
            "absolute_pressure_range_source_units": [float(pressure.min()), float(pressure.max())],
            "divergence_rms_source_units": float(np.sqrt(np.square(divergence).mean())),
            "gradient_frobenius_rms_source_units": float(np.sqrt(np.square(gradient).sum(axis=(1, 2)).mean())),
            "carreau_yasuda_assuming_si_relative_l2": float(np.linalg.norm(supplied_mu-expected_mu)/np.linalg.norm(expected_mu)),
            "carreau_yasuda_assuming_si_max_absolute_difference": float(np.abs(supplied_mu-expected_mu).max()),
            "wall_vector_norm_vs_magnitude_relative_l2": float(np.linalg.norm(np.linalg.norm(wss_vector, axis=1)-wss_magnitude)/np.linalg.norm(wss_magnitude)),
            "wall_vector_norm_vs_magnitude_max_absolute_difference": float(np.abs(np.linalg.norm(wss_vector, axis=1)-wss_magnitude).max()),
        })
    positions = np.stack([blood[f"{a}_coordinate"][0] for a in AXES], axis=1)
    unique = len(np.unique(positions, axis=0))
    report = {
        "schema": "hemo-public-pulsatile-inspection-v1", "asset_integrity_passed": True,
        "dataset": manifest["dataset"], "revision": manifest["revision"], "case": manifest["case"],
        "license": manifest["license"], "manifest_sha256": sha(MANIFEST), "asset_sha256": hashes,
        "script_sha256": sha(__file__), "fetch_verifier_sha256": sha(Path(__file__).with_name("fetch_aneug_assets.py")),
        "python": platform.python_version(), "torch": torch.__version__, "numpy": np.__version__,
        "blood": blood_report, "wall": wall_report,
        "unique_blood_coordinate_rows_first_frame": unique,
        "blood_coordinate_rows_first_frame": len(positions), "frames": frames,
        "physical_time_metadata_in_tensors": False, "volume_connectivity_in_tensors": False,
        "unit_metadata_in_tensors": False, "trained_pressure_velocity_weights_obtained": False,
        "scientific_acceptance": False, "full_system_complete": False,
        "scope": "Integrity, dimensions and numerical inspection of one synthetic public CFD case. Index order is preserved. Source units are not silently converted; the constitutive comparison explicitly assumes SI. No timestamps, volume elements, anatomical labels, pressure reference offset or neural predictions are invented.",
        "wall_seconds": time.monotonic()-started,
    }
    with args.output.open("x") as stream:
        json.dump(report, stream, indent=2, allow_nan=False)
        stream.write("\n")
    print(json.dumps({"integrity_passed": True, "blood_shape": blood_report["shape"],
                      "wall_shape": wall_report["shape"], "unique_points": unique,
                      "maximum_constitutive_relative_l2": max(f["carreau_yasuda_assuming_si_relative_l2"] for f in frames),
                      "maximum_wall_norm_relative_l2": max(f["wall_vector_norm_vs_magnitude_relative_l2"] for f in frames),
                      "seconds": report["wall_seconds"]}))


if __name__ == "__main__":
    main()
