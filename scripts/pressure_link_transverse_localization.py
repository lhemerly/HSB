#!/usr/bin/env python3
"""Localize transverse energy in the existing synthetic link-closure runs."""
import argparse
import gzip
import hashlib
import json
from pathlib import Path

import numpy as np

from audit_fractional_angle_holdout import H, L, T, exact, geometric_reference
from audit_sparse_pressure_vulkan import field


CASES = {
    "fractional-8-cpu": "n8-1x-link",
    "fractional-16-cpu": "n16-1x-link",
    "fractional-16-2x-cpu": "n16-2x-link",
    "fractional-16-4x-cpu": "n16-4x-link",
}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def partitions(coordinate, transverse, spanwise, lower, upper):
    """Partition a nonempty selected region into equal, closed-end bins."""
    coordinate = np.asarray(coordinate, dtype=np.float64)
    transverse = np.asarray(transverse, dtype=np.float64)
    spanwise = np.asarray(spanwise, dtype=np.float64)
    if (coordinate.ndim != 1 or not len(coordinate)
            or coordinate.shape != transverse.shape or coordinate.shape != spanwise.shape
            or not np.isfinite([lower, upper]).all() or lower >= upper
            or not np.isfinite(coordinate).all() or not np.isfinite(transverse).all()
            or not np.isfinite(spanwise).all()
            or np.any(coordinate < lower) or np.any(coordinate > upper)):
        raise ValueError("invalid partition inputs")
    bins = np.minimum(((coordinate - lower) / (upper - lower) * 4).astype(int), 3)
    energy = transverse**2 + spanwise**2
    total = float(energy.sum())
    if not np.isfinite(total):
        raise ValueError("transverse energy overflow")
    rows = []
    for i in range(4):
        selected = bins == i
        count = int(selected.sum())
        amount = float(energy[selected].sum())
        rows.append({"bin": i, "count": count, "energy": amount,
                     "energy_share": amount / total if total else None,
                     "signed_transverse_mean_m_s": float(transverse[selected].mean()) if count else None})
    if sum(row["count"] for row in rows) != len(coordinate) or not np.isclose(
            sum(row["energy"] for row in rows), total, rtol=1e-13, atol=0):
        raise ValueError("partition does not conserve sample energy")
    return rows, total


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("fixtures", type=Path)
    parser.add_argument("replays", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    fixture_check = json.loads((args.fixtures / "report-comparison.json").read_text())
    fixture_run = json.loads((args.fixtures / "comparison.json").read_text())
    replay_check = json.loads((args.replays / "comparison.json").read_text())
    published = json.loads((root / "docs/evidence/pressure-oblique-link-closure-audit.json").read_text())
    if replay_check["source_mismatches"]:
        raise ValueError("forward replay sources differ from the archived record")
    result = {"schema": "pressure-link-transverse-localization-v1", "clinical_validation": False,
              "input_sha256": {}, "cases": {}}
    for path in (Path(__file__), root / "docs/pressure-link-transverse-localization-plan.md",
                 root / "docs/evidence/pressure-oblique-link-closure-audit.json",
                 root / "docs/evidence/fractional-pressure-angle-holdout-run.json",
                 root / "docs/evidence/fractional-angle-timestep-run.json",
                 root / "scripts/audit_fractional_angle_holdout.py",
                 root / "scripts/audit_sparse_pressure_vulkan.py",
                 root / "scripts/audit_sparse_pressure_replay.py",
                 root / "scripts/run_fractional_angle_holdout.py",
                 args.fixtures / "report-comparison.json", args.fixtures / "comparison.json",
                 args.replays / "comparison.json"):
        result["input_sha256"][str(path)] = sha(path)
    for name, key in CASES.items():
        fcheck = fixture_check["cases"][name]
        if (len(fcheck["binary_files"]) != 11 or not all(fcheck["binary_files"].values())
                or set(fcheck["report_differences"]) != {"/wall_s", "/one/wall_s", "/two/wall_s", "/full/wall_s"}
                or not replay_check["cases"][name]["matches_published_audit_metrics"]):
            raise ValueError("fixture or replay comparison failed")
        fixture = args.fixtures / name
        replay = args.replays / name
        record = ("fractional-pressure-angle-holdout-run.json" if name in
                  ("fractional-8-cpu", "fractional-16-cpu") else "fractional-angle-timestep-run.json")
        archived = json.loads((root / "docs/evidence" / record).read_text())["runs"][name]["outputs"]
        if any(sha(fixture / p) != h for p, h in archived.items() if p != "report.json"):
            raise ValueError("fixture binary differs from archived hash")
        for p, h in archived.items():
            if p != "report.json":
                result["input_sha256"][str(fixture / p)] = h
        if sha(fixture / "report.json") != fixture_run["cases"][name]["actual_sha256"]["report.json"]:
            raise ValueError("fixture report changed since its comparison")
        for path in (fixture / "report.json", fixture / "indices.u32", replay / "report.json", replay / "terminal.f64.gz"):
            result["input_sha256"][str(path)] = sha(path)
        r = json.loads((fixture / "report.json").read_text())
        rr = json.loads((replay / "report.json").read_text())
        if not rr["completed"] or sha(replay / "terminal.f64.gz") != rr["outputs"]["terminal.f64.gz"]:
            raise ValueError("missing or invalid terminal replay")
        idx = np.fromfile(fixture / "indices.u32", dtype="<u4")
        with gzip.open(replay / "terminal.f64.gz", "rb") as stream:
            pop = np.frombuffer(stream.read(), dtype="<f8").reshape(-1, 19)
        if len(idx) != 4 * len(pop):
            raise ValueError("unexpected periodic-plane population size")
        _, velocity = field(np.tile(pop, (4, 1)), r)
        original, _, _, _, axial, radial = geometric_reference(r)
        select = original[idx] & (axial[idx] >= .25 * L) & (axial[idx] <= .75 * L)
        v = velocity[select]
        transverse = -v[:, 0] * r["sin"] + v[:, 1] * r["cos"]
        spanwise = v[:, 2]
        radial_rows, energy = partitions(radial[idx][select], transverse, spanwise, 0., H)
        axial_rows, axial_energy = partitions(axial[idx][select], transverse, spanwise, .25 * L, .75 * L)
        if not np.isclose(energy, axial_energy, rtol=1e-13, atol=0):
            raise ValueError("inconsistent partition totals")
        norm = float(np.linalg.norm(exact(radial[idx][select], T)))
        if not np.isfinite(norm) or norm <= 0:
            raise ValueError("invalid reference norm")
        ratio = float(np.sqrt(energy) / norm)
        expected = published["results"][key]["metrics"]["transverse_fraction"]
        if not np.isclose(ratio, expected, rtol=1e-12, atol=1e-15) or not np.isclose(
                ratio, rr["reference_errors"]["transverse_fraction"], rtol=1e-12, atol=1e-15):
            raise ValueError("transverse metric does not match the recorded result")
        result["cases"][name] = {"sample_count": int(select.sum()), "transverse_fraction": ratio,
                                  "reference_norm_m_s": norm, "transverse_energy_m2_s2": energy,
                                  "signed_transverse_min_m_s": float(transverse.min()),
                                  "signed_transverse_max_m_s": float(transverse.max()),
                                  "absolute_spanwise_max_m_s": float(np.abs(spanwise).max()),
                                  "radial_quarters": radial_rows, "axial_middle_half_quarters": axial_rows}
    with args.output.open("x") as stream:
        json.dump(result, stream, indent=2, allow_nan=False)
        stream.write("\n")


if __name__ == "__main__":
    main()
