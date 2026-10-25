#!/usr/bin/env python3
"""Fetch the pinned public SEGNN research release for local evaluation only."""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import time
import urllib.request

COMMIT = "9fe4e852fb1ae174b4a9861a42a6291ec569710f"
ASSETS = (
    ("neural_network_weights.pt", "Xi9lLoynd2Tmjlv", 201985,
     "b9540e1bec63c2c58944220b6a1e291e68e44927f6e3d2597aea24fbfbf4bf2a"),
    ("lumen_tiny.hdf5", "11ysmYJGR8fMvOg", 424442012,
     "7c6b6d2f33b0a9036704bc4555daf76199e01fff10835c61027d4e416dc2c7ad"),
)


def sha(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, required=True)
    args = parser.parse_args()
    source = args.root / "upstream" / "segnn-hemodynamics"
    if not source.exists():
        source.parent.mkdir(parents=True, exist_ok=True)
        subprocess.run(["git", "clone", "https://github.com/sukjulian/segnn-hemodynamics", str(source)], check=True)
        subprocess.run(["git", "-C", str(source), "checkout", "--detach", COMMIT], check=True)
    assert subprocess.check_output(["git", "-C", str(source), "rev-parse", "HEAD"], text=True).strip() == COMMIT
    assert not subprocess.check_output(["git", "-C", str(source), "status", "--porcelain"], text=True)
    assets = args.root / "assets"
    assets.mkdir(parents=True, exist_ok=True)
    records = []
    for name, share, size, expected in ASSETS:
        path = assets / name
        url = f"https://surfdrive.surf.nl/files/index.php/s/{share}/download"
        started = time.perf_counter()
        reused = path.exists()
        if not reused:
            temporary = path.with_suffix(path.suffix + ".part")
            written = 0
            with urllib.request.urlopen(url, timeout=90) as response, temporary.open("xb") as stream:
                while chunk := response.read(1024 * 1024):
                    written += len(chunk)
                    assert written <= size, "download size exceeds pinned release"
                    stream.write(chunk)
            assert temporary.stat().st_size == size and sha(temporary) == expected
            temporary.rename(path)
        assert path.stat().st_size == size and sha(path) == expected
        records.append({"name": name, "source_url": url, "bytes": size, "sha256": expected,
                        "reused_verified_file": reused, "seconds": time.perf_counter()-started})
    # Do not overwrite a prior download ledger.
    ledger = assets / f"verified-{time.time_ns()}.json"
    with ledger.open("x") as stream:
        json.dump({"upstream_commit": COMMIT, "assets": records,
                   "license_status": "upstream code MIT; separate weights/data redistribution license unresolved"}, stream, indent=2)
        stream.write("\n")
    print(ledger)


if __name__ == "__main__":
    main()
