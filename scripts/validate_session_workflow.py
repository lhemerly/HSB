#!/usr/bin/env python3
"""Record a local synthetic expiry/recovery workflow and verify its retained bytes.

Build first: cargo build --release -p hemo-lifecycle --example session_workflow --locked
No download, clinical input or external publication is performed.
"""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import platform
import resource
import subprocess
import time
import uuid


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("data/lifecycle-validation/run.json"))
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = root / "target/release/examples/session_workflow"
    if not binary.is_file():
        parser.error("release example is absent; run the documented build first")
    sources = [root / "Cargo.toml", root / "Cargo.lock", Path(__file__).resolve()]
    for crate in (root / "crates").iterdir():
        sources.append(crate / "Cargo.toml")
        for folder in ["src", "tests", "examples"]:
            for extension in ["*.rs", "*.wgsl"]:
                sources.extend((crate / folder).rglob(extension))
    hashes = {str(p.relative_to(root)): digest(p) for p in sorted(sources)}
    binary_hash = digest(binary)
    run_dir = root / "data/lifecycle-validation/runs" / str(uuid.uuid4())
    run_dir.parent.mkdir(parents=True, exist_ok=True)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.monotonic()
    process = subprocess.run([str(binary), str(run_dir)], cwd=root, capture_output=True, text=True, timeout=180)
    wall = time.monotonic() - start
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if process.returncode:
        raise SystemExit(f"workflow failed ({process.returncode}): {process.stderr}")
    example = json.loads(process.stdout)
    if (example["schema"] != "hemo-session-workflow-v1" or example["data_kind"] != "synthetic"
            or example["external_publication"] or example["case"]["origin"] != "synthetic_fixture"):
        raise SystemExit("unexpected workflow provenance")
    for field in ["close_was_pending", "recovered_after_registry_restart", "identical_case_bytes_after_retry", "case_id_differs_from_session"]:
        if example[field] is not True:
            raise SystemExit(f"failed invariant: {field}")
    receipt = example["receipt"]
    retained = run_dir / "dataset" / f"{receipt['case_id']}.json"
    if (len(list((run_dir / "dataset").iterdir())) != 1 or list((run_dir / "outbox").iterdir())
            or list((run_dir / "checkpoints").glob("*.json"))
            or digest(retained) != receipt["sha256"] or retained.stat().st_size != receipt["bytes"]
            or json.loads(retained.read_text()) != example["case"]):
        raise SystemExit("retained record or cleanup verification failed")
    if digest(binary) != binary_hash or any(digest(root / name) != value for name, value in hashes.items()):
        raise SystemExit("source or binary changed during workflow; discard this record")
    record = {
        "schema": "hemo-session-workflow-validation-v1",
        "recorded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "example": example,
        "local_run_directory": str(run_dir.relative_to(root)),
        "process": {"wall_seconds": wall, "user_cpu_seconds": after.ru_utime - before.ru_utime,
                    "system_cpu_seconds": after.ru_stime - before.ru_stime,
                    "peak_rss_bytes": after.ru_maxrss * (1 if platform.system() == "Darwin" else 1024)},
        "host": {"os": platform.system(), "kernel": platform.release(), "architecture": platform.machine()},
        "binary_sha256": binary_hash, "source_sha256": hashes, "stderr": process.stderr,
        "limitations": ["Synthetic local files, not a deployed public dataset or clinical accuracy study.",
                        "Registry/storage adapters restart within one process; no power-loss/storage-controller durability test.",
                        "This example covers final-outbox recovery; actual active-checkpoint SIGKILL recovery is tested separately.",
                        "Source hashes describe files at run time; build the release example immediately before recording.",
                        "Single timing observation with uncontrolled host load, not a latency benchmark."],
    }
    output = args.output if args.output.is_absolute() else root / args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps({"output": str(output), "dataset_records": 1, "receipt": receipt,
                      "outbox_empty": True, "checkpoints_empty": True}, indent=2))


if __name__ == "__main__":
    main()
