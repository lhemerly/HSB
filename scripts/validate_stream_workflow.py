#!/usr/bin/env python3
"""Verify a synthetic HTTP/WebSocket workflow and freeze source/artifact hashes.

Build first: cargo build --release -p hemo-api --example stream_workflow --locked
No clinical input, downloads, external deployment or public publication.
"""
import argparse
import datetime
import hashlib
import json
from pathlib import Path
import platform
import resource
import statistics
import subprocess
import time
import uuid


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("data/stream-validation/workflow.json"))
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = root / "target/release/examples/stream_workflow"
    if not binary.is_file():
        parser.error("build the release stream_workflow example first")
    sources = [root / "Cargo.toml", root / "Cargo.lock", Path(__file__).resolve(), root / ".github/workflows/ci.yml"]
    for crate in (root / "crates").iterdir():
        sources.append(crate / "Cargo.toml")
        for folder in ["src", "tests", "examples"]:
            for extension in ["*.rs", "*.wgsl"]:
                sources.extend((crate / folder).rglob(extension))
    hashes = {str(p.relative_to(root)): digest(p) for p in sorted(sources)}
    binary_hash = digest(binary)
    run_dir = root / "data/stream-validation/runs" / str(uuid.uuid4())
    run_dir.parent.mkdir(parents=True, exist_ok=True)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    started = time.monotonic()
    process = subprocess.run([str(binary), str(run_dir)], cwd=root, capture_output=True, text=True, timeout=180)
    wall = time.monotonic() - started
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if process.returncode:
        raise SystemExit(f"stream workflow failed ({process.returncode}): {process.stderr}")
    example = json.loads(process.stdout)
    assert example["schema"] == "hemo-stream-workflow-v1" and example["data_kind"] == "synthetic"
    assert example["authentication"] == "single_use_stream_ticket"
    assert example["external_publication"] is False and example["case"]["origin"] == "synthetic_fixture"
    packets_path, canonical_path = run_dir / "packets.json", run_dir / "canonical-frames.json"
    assert digest(packets_path) == example["packets_sha256"]
    assert digest(canonical_path) == example["canonical_frames_sha256"]
    packets, canonical = json.loads(packets_path.read_text()), json.loads(canonical_path.read_text())
    next_index, delivered, skipped = 0, 0, 0
    sent_times, received_times = [], []
    for sequence, entry in enumerate(packets, 1):
        packet = entry["packet"]
        assert packet["packet_sequence"] == sequence
        assert packet["identity"]["run_id"] == example["run"]["run_id"]
        assert packet["identity"]["run_sequence"] == example["run"]["run_sequence"]
        assert packet["identity"]["revision_id"] == example["run"]["revision_id"]
        assert len(packet["frames"]) <= example["hello"]["frames_per_packet"]
        gap = packet["frames"][0]["frame_index"] - next_index if packet["frames"] else 0
        assert gap == packet["skipped_source_frames"] and gap >= 0
        skipped += gap
        for sample in packet["frames"]:
            index = sample["frame_index"]
            assert index >= next_index and sample["sample"] == canonical[index]
            next_index, delivered = index + 1, delivered + 1
        sent_times.append(packet["connection_elapsed_seconds"])
        received_times.append(entry["received_elapsed_seconds"])
    assert next_index == delivered + skipped == len(canonical) == example["canonical_frames"]
    assert (delivered, skipped, len(packets)) == (example["delivered_frames"], example["skipped_source_frames"], example["packets"])
    last = packets[-1]["packet"]
    assert last["complete"] and last["run_status"] == "committed"
    assert last["committed_generation"] == example["run"]["generation"]
    receipt = example["receipt"]
    retained = run_dir / "dataset" / (receipt["case_id"] + ".json")
    assert retained.stat().st_size == receipt["bytes"] and digest(retained) == receipt["sha256"]
    assert json.loads(retained.read_text()) == example["case"]
    assert len(list((run_dir / "dataset").iterdir())) == 1 and not list((run_dir / "outbox").iterdir())
    assert not list((run_dir / "checkpoints").glob("*.json"))
    assert example["stream_closed_after_delete"] and example["stream_matches_canonical"]
    assert digest(binary) == binary_hash and all(digest(root / name) == value for name, value in hashes.items())

    def intervals(times):
        values = [1000 * (b - a) for a, b in zip(times, times[1:])]
        assert all(value >= 0 for value in values)
        return {"count": len(values), "minimum_ms": min(values) if values else None,
                "median_ms": statistics.median(values) if values else None, "maximum_ms": max(values) if values else None}

    record = {"schema": "hemo-stream-workflow-validation-v1", "recorded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
              "example": example, "local_run_directory": str(run_dir.relative_to(root)),
              "server_packet_intervals": intervals(sent_times), "client_packet_intervals": intervals(received_times),
              "process": {"wall_seconds": wall, "user_cpu_seconds": after.ru_utime - before.ru_utime,
                          "system_cpu_seconds": after.ru_stime - before.ru_stime,
                          "peak_rss_bytes": after.ru_maxrss * (1 if platform.system() == "Darwin" else 1024)},
              "host": {"os": platform.system(), "kernel": platform.release(), "architecture": platform.machine()},
              "binary_sha256": binary_hash, "source_sha256": hashes, "stderr": process.stderr,
              "limitations": ["Synthetic CPU 1D fixture; no patient-based accuracy or trained 3D inference.",
                              "One loopback timing observation with uncontrolled host load, not a hard real-time guarantee.",
                              "Transport gaps are explicit and every delivered sample is compared with the full committed run.",
                              "The API library hosts this example; the separate REST workflow exercises the configured server binary.",
                              "No external deployment/publication; raw-session restoration and complete memory erasure are not provided.",
                              "Build the release example immediately before recording; hashes describe files at run time."]}
    output = args.output if args.output.is_absolute() else root / args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps({"output": str(output), "packets": len(packets), "delivered_frames": delivered,
                      "skipped_frames": skipped, "provisional_packets": example["provisional_packets"],
                      "server_packet_intervals": record["server_packet_intervals"], "receipt": receipt}, indent=2))


if __name__ == "__main__":
    main()
