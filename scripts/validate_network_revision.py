#!/usr/bin/env python3
"""Record the synthetic revision -> 1D/RCR example and its exact run inputs.

Build first: cargo build --release -p hemo-intervene --example revision_demo --locked
This standard-library script downloads nothing and publishes no cases.
"""
import argparse
import datetime
import hashlib
import json
import math
from pathlib import Path
import platform
import resource
import subprocess
import time


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("data/network-validation/revision-demo.json"))
    parser.add_argument("--gpu", action="store_true")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = root / "target/release/examples/revision_demo"
    if not binary.is_file():
        parser.error("release example is absent; run the documented build first")
    sources = [root / "Cargo.toml", root / "Cargo.lock", Path(__file__).resolve()]
    for crate in ["hemo-core", "hemo-geom", "hemo-intervene", "hemo-solver-1d", "hemo-solver-0d"]:
        directory = root / "crates" / crate
        sources.append(directory / "Cargo.toml")
        for folder in ["src", "tests", "examples"]:
            for extension in ["*.rs", "*.wgsl"]:
                sources.extend((directory / folder).rglob(extension))
    hashes = {str(p.relative_to(root)): digest(p) for p in sorted(sources)}
    binary_hash = digest(binary)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    started = time.monotonic()
    command = [str(binary)] + (["--gpu"] if args.gpu else [])
    result = subprocess.run(command, cwd=root, capture_output=True, text=True, timeout=180)
    wall = time.monotonic() - started
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if result.returncode:
        raise SystemExit(f"example failed ({result.returncode}): {result.stderr}")
    if digest(binary) != binary_hash or any(digest(root / name) != value for name, value in hashes.items()):
        raise SystemExit("source or binary changed during the run; discard it")
    output = json.loads(result.stdout)
    if output["schema"] != "hemo-intervention-revision-demo-v2" or output["published_case"] or output["clinical_prediction"]:
        raise SystemExit("unexpected example schema/provenance")
    names = ["baseline_network", "revised_network", "restricted_revised_network"]
    for name in names:
        run = output[name]
        if run["duration_seconds"] != 0.2 or run["steps"] <= 0:
            raise SystemExit(f"{name}: incomplete network integration")
        if any(not math.isfinite(v) for v in run.values() if isinstance(v, (int, float))):
            raise SystemExit(f"{name}: nonfinite result")
        if abs(run["summed_volume_balance_error_m3"]) > 1e-16:
            raise SystemExit(f"{name}: failed conservation check")
        if abs(run["external_volume_in_m3"] / 2e-8 - 1) > 1e-6:
            raise SystemExit(f"{name}: prescribed pulse integral mismatch")
    baseline, revised, restricted = [output[n] for n in names]
    if not (baseline["sampled_peak_vessel_pressure_drop_pa"] > revised["sampled_peak_vessel_pressure_drop_pa"]
            < restricted["sampled_peak_vessel_pressure_drop_pa"]):
        raise SystemExit("synthetic pressure response did not follow this fixture's expected ordering")
    record = {
        "schema": "hemo-network-revision-validation-v1",
        "recorded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "example": output,
        "process": {
            "wall_seconds": wall,
            "user_cpu_seconds": after.ru_utime - before.ru_utime,
            "system_cpu_seconds": after.ru_stime - before.ru_stime,
            "peak_resident_memory_bytes": after.ru_maxrss * (1 if platform.system() == "Darwin" else 1024),
        },
        "host": {"os": platform.system(), "kernel": platform.release(), "architecture": platform.machine()},
        "rustc_in_recording_environment": subprocess.run(["rustc", "-Vv"], capture_output=True, text=True, check=True).stdout.strip(),
        "binary_sha256": binary_hash,
        "source_sha256": hashes,
        "stderr": result.stderr,
        "limitations": [
            "Synthetic geometry and a prescribed pulse; no independent patient/clinical accuracy evidence.",
            "Piecewise midpoint circular areas and homogeneous effective wall properties.",
            "Single-run timing includes solver allocations and validation; not a latency distribution.",
            "Source hashes describe run-time files; rebuild first to establish source/binary correspondence.",
            "Compiler string reports the recording environment, not embedded compiler attestation.",
        ],
    }
    destination = args.output if args.output.is_absolute() else root / args.output
    destination.parent.mkdir(parents=True, exist_ok=True)
    destination.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps({"output": str(destination), "pressure_drop_pa": {
        n: output[n]["sampled_peak_vessel_pressure_drop_pa"] for n in names
    }}, indent=2))


if __name__ == "__main__":
    main()
