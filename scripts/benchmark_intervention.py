#!/usr/bin/env python3
"""Record a synthetic GPU benchmark, source hashes and process resources.

Build first: cargo build --release -p hemo-intervene --example benchmark_deformation --locked
This script uses the standard library and never downloads data or dependencies.
"""
import argparse
import datetime
import hashlib
import json
import os
from pathlib import Path
import platform
import resource
import subprocess
import time


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("data/intervention-benchmark/run.json"))
    parser.add_argument("--rings", type=int, default=781)
    parser.add_argument("--around", type=int, default=128)
    parser.add_argument("--capsules", type=int, default=32)
    parser.add_argument("--samples", type=int, default=30)
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = root / "target/release/examples/benchmark_deformation"
    if not binary.is_file():
        parser.error("release example is absent; run the documented Cargo build first")
    sources = [root / "Cargo.toml", root / "Cargo.lock", Path(__file__).resolve()]
    for crate in ["hemo-core", "hemo-geom", "hemo-intervene"]:
        sources.append(root / "crates" / crate / "Cargo.toml")
        sources.extend((root / "crates" / crate / "src").rglob("*.rs"))
        sources.extend((root / "crates" / crate / "src").rglob("*.wgsl"))
    sources.extend([root / "crates/hemo-intervene/tests/common/mod.rs", root / "crates/hemo-intervene/examples/benchmark_deformation.rs"])
    hashes = {str(path.relative_to(root)): digest(path) for path in sorted(sources)}
    binary_hash = digest(binary)
    # This is the first child process: ru_maxrss below belongs to the example,
    # not the Cargo build or a previously executed subprocess.
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    started = time.monotonic()
    result = subprocess.run([str(binary), str(args.rings), str(args.around), str(args.capsules), str(args.samples)], cwd=root, capture_output=True, text=True, timeout=180)
    elapsed = time.monotonic() - started
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if result.returncode:
        raise SystemExit(f"benchmark failed ({result.returncode}): {result.stderr}")
    if digest(binary) != binary_hash or any(digest(root / path) != value for path, value in hashes.items()):
        raise SystemExit("source or binary changed during benchmark; discard this run")
    measurements = json.loads(result.stdout)
    cpu = "unknown"
    cpuinfo = Path("/proc/cpuinfo")
    if cpuinfo.is_file():
        cpu = next((line.split(":", 1)[1].strip() for line in cpuinfo.read_text().splitlines() if line.startswith("model name")), cpu)
    run = {
        "recorded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "measurements": measurements,
        "process": {
            "wall_seconds": elapsed,
            "user_cpu_seconds": after.ru_utime - before.ru_utime,
            "system_cpu_seconds": after.ru_stime - before.ru_stime,
            "peak_resident_memory_bytes": after.ru_maxrss * (1 if platform.system() == "Darwin" else 1024),
        },
        "host": {"cpu": cpu, "os": platform.system(), "kernel": platform.release(), "architecture": platform.machine(), "logical_cpus": os.cpu_count()},
        "rustc_in_recording_environment": subprocess.run(["rustc", "-Vv"], capture_output=True, text=True, check=True).stdout.strip(),
        "binary_sha256": binary_hash,
        "source_sha256": hashes,
        "stderr": result.stderr,
        "limitations": ["Synthetic fixture, not patient or clinical validation.", "CPU/GPU comparison checks implementation parity, not independent biomechanical accuracy.", "GPU timestamps exclude transfer, CPU residual/face validation and output construction.", "Observed on one GPU/driver; other platforms and cold-driver states are unvalidated.", "Binary must be rebuilt before use; source hashes describe the files at run time, not attested embedded build provenance."],
    }
    output = args.output if args.output.is_absolute() else root / args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(run, indent=2) + "\n")
    print(json.dumps({"output": str(output.relative_to(root)) if output.is_relative_to(root) else str(output), "gpu_compute_seconds": measurements["gpu_compute_seconds_summary"], "validated_prepared_seconds": measurements["validated_prepared_operation_seconds_summary"], "maximum_parity_error_m": measurements["cpu_gpu_maximum_error_m"]}, indent=2))


if __name__ == "__main__":
    main()
