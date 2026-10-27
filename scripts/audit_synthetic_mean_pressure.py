#!/usr/bin/env python3
"""Independent audit of a previously saved synthetic mean-pressure analysis."""
import hashlib
import json
import math
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
BUNDLE = ROOT / "data/circuit-sensitivity-v2/bundle"
ANALYSIS = ROOT / "data/synthetic-mean-pressure-v1/analysis.json"
SELECTION = ROOT / "examples/synthetic-circuit-mean-pressure.json"
OUTPUT = ROOT / "docs/evidence/synthetic-mean-pressure-audit.json"


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def pressure(law, volume, unstressed, t):
    if law["kind"] == "vascular":
        return law["reference_pressure_pa"] + (volume - unstressed) / law["compliance_m3_per_pa"]
    assert law["kind"] == "chamber"
    phase = (t / law["period_s"] - law["phase"]) % 1.0
    activation = math.sin(math.pi * phase / law["active_fraction"]) ** 2 if phase < law["active_fraction"] else 0.0
    elastance = law["minimum_elastance_pa_per_m3"] + (law["maximum_elastance_pa_per_m3"] - law["minimum_elastance_pa_per_m3"]) * activation
    return elastance * (volume - unstressed)


def mean(run, compartment, index, samples):
    assert run["status"] == "passed_numerical_checks"
    trajectory = run["data"]["trajectory"]
    times = trajectory["times_seconds"][samples + 1:]
    volumes = trajectory["volumes_m3"][samples + 1:]
    assert len(times) == len(volumes) == samples + 1
    values = [pressure(compartment["pressure_law"], v[index], compartment["unstressed_volume_m3"], t) for t, v in zip(times, volumes)]
    assert all(math.isfinite(x) for x in values)
    duration = times[-1] - times[0]
    assert duration > 0 and all(b > a for a, b in zip(times, times[1:]))
    return math.fsum((a * 0.5 + b * 0.5) * (y - x) for a, b, x, y in zip(values, values[1:], times, times[1:])) / duration


def main():
    checks = json.loads((BUNDLE / "checksums.json").read_text())
    for name, key in [("manifest.json", "manifest_sha256"), ("report.json", "report_sha256"), ("run.json", "run_sha256")]:
        assert digest(BUNDLE / name) == checks[key]
    manifest = json.loads((BUNDLE / "manifest.json").read_text())
    report = json.loads((BUNDLE / "report.json").read_text())
    analysis = json.loads(ANALYSIS.read_text())
    selection = json.loads(SELECTION.read_text())
    provenance = analysis["provenance"]
    assert provenance["manifest_sha256"] == checks["manifest_sha256"]
    assert provenance["report_sha256"] == checks["report_sha256"]
    assert provenance["selection_sha256"] == digest(SELECTION)
    assert provenance["executable_sha256"] == digest(ROOT / "target/debug/hemo-research")
    assert report["case_id"] == manifest["case_id"] == analysis["case_id"]
    samples = manifest["plan"]["samples_per_cycle"]
    rows = []
    for si, scenario in enumerate(manifest["scenarios"]):
        saved = report["scenarios"][si]
        assert saved["scenario_id"] == scenario["id"] == analysis["scenario_ids"][si]
        for mi, metric in enumerate(selection["metrics"]):
            index = metric["index"]
            compartment = scenario["compartments"][index]
            baseline = mean(saved["baseline"], compartment, index, samples)
            for ci, candidate in enumerate(manifest["candidates"]):
                assert candidate["id"] == saved["candidates"][ci]["candidate_id"] == analysis["candidates"][ci]["candidate_id"]
                item = analysis["candidates"][ci]["metrics"][mi]
                assert item["metric"] == metric and item["unit"] == "Pa" and item["complete"]
                pair = item["scenario_pairs"][si]
                assert pair["scenario_id"] == scenario["id"] and pair["sample_count"] == samples + 1
                actual = mean(saved["candidates"][ci]["outcome"], compartment, index, samples)
                errors = [abs(pair["baseline"] - baseline), abs(pair["candidate"] - actual), abs(pair["difference"] - (actual - baseline))]
                assert max(errors) <= 1e-7
                rows.append({"scenario": scenario["id"], "candidate": candidate["id"], "metric": metric["id"], "baseline_pa": baseline, "candidate_pa": actual, "absolute_errors_pa": errors})
    assert len(rows) == 18
    source_paths = ["Cargo.lock", "crates/hemo-research/src/sensitivity.rs", "crates/hemo-solver-0d/src/circuit.rs", "docs/synthetic-mean-pressure-plan.md"]
    result = {"schema": "synthetic-mean-pressure-audit-v1", "status": "passed", "unique_run_metric_values": 27, "paired_differences": len(rows), "absolute_tolerance_pa": 1e-7, "maximum_error_pa": max(max(r["absolute_errors_pa"]) for r in rows), "analysis_sha256": digest(ANALYSIS), "selection_sha256": digest(SELECTION), "manifest_sha256": checks["manifest_sha256"], "report_sha256": checks["report_sha256"], "executable_sha256": provenance["executable_sha256"], "auditor_sha256": digest(Path(__file__)), "selected_source_sha256": {p: digest(ROOT / p) for p in source_paths}, "rows": rows}
    with OUTPUT.open("x") as f:
        json.dump(result, f, indent=2, allow_nan=False)
        f.write("\n")
    print(json.dumps({k: result[k] for k in ("status", "unique_run_metric_values", "paired_differences", "maximum_error_pa")}))


if __name__ == "__main__":
    main()
