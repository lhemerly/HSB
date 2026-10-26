#!/usr/bin/env python3
"""Fetch the pinned AneuG-Flow reference case; never execute upstream code."""
import argparse
import hashlib
import json
from pathlib import Path
import time
import urllib.request

MANIFEST = Path(__file__).with_name("aneug-assets.json")


def verify(path, item):
    if path.stat().st_size != item["bytes"]:
        raise ValueError(f"incorrect size: {path}")
    sha256 = hashlib.sha256()
    blob = hashlib.sha1(f"blob {item['bytes']}\0".encode())
    with path.open("rb") as stream:
        while chunk := stream.read(4 * 1024 * 1024):
            sha256.update(chunk)
            blob.update(chunk)
    digest = sha256.hexdigest()
    if item["sha256"] and digest != item["sha256"]:
        raise ValueError(f"incorrect SHA-256: {path}")
    if item["git_blob_sha1"] and blob.hexdigest() != item["git_blob_sha1"]:
        raise ValueError(f"incorrect pinned Git blob: {path}")
    return digest


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads(MANIFEST.read_text())
    assets = args.root / "assets"
    assets.mkdir(parents=True, exist_ok=True)
    records = []
    for item in manifest["files"]:
        relative = Path(item["path"])
        if relative.is_absolute() or ".." in relative.parts:
            raise ValueError("invalid pinned asset path")
        path = assets / relative
        path.parent.mkdir(parents=True, exist_ok=True)
        reused = path.exists()
        start = time.monotonic()
        url = (f"https://huggingface.co/datasets/{manifest['dataset']}/resolve/"
               f"{manifest['revision']}/{relative.as_posix()}?download=true")
        if not reused:
            part = path.with_suffix(path.suffix + ".part")
            received = 0
            with urllib.request.urlopen(url, timeout=60) as response, part.open("xb") as output:
                if response.status != 200:
                    raise ValueError("expected a complete asset response")
                while chunk := response.read(4 * 1024 * 1024):
                    received += len(chunk)
                    if received > item["bytes"]:
                        raise ValueError("asset exceeds pinned size")
                    output.write(chunk)
            verify(part, item)
            part.rename(path)
        digest = verify(path, item)
        records.append({"path": relative.as_posix(), "bytes": item["bytes"],
                        "sha256": digest, "source_url": url,
                        "reused_verified_file": reused, "seconds": time.monotonic() - start})
        print(f"verified {relative}", flush=True)
    ledger = assets / f"verified-{time.time_ns()}.json"
    with ledger.open("x") as stream:
        json.dump({"manifest_sha256": hashlib.sha256(MANIFEST.read_bytes()).hexdigest(),
                   "dataset": manifest["dataset"], "revision": manifest["revision"],
                   "license": manifest["license"], "files": records}, stream, indent=2)
        stream.write("\n")
    print(ledger)


if __name__ == "__main__":
    main()
