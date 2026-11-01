#!/usr/bin/env python3
"""Decode the pinned public VMTK fixture independently for local comparison.

Requires NumPy. Source and generated coordinates remain local under the VMR
research terms; this is a format comparison, not anatomical ground truth.
"""
import argparse
import hashlib
import json
import os
from pathlib import Path

from validate_centerline_reference import FILES, reader


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("new_reference", type=Path)
    args = parser.parse_args()
    expected = FILES["vmr-0159-aorta-centerline.vtp"]
    if hashlib.sha256(args.source.read_bytes()).hexdigest() != expected:
        raise ValueError("unexpected source hash")
    data = reader(args.source)
    points = data('.//Points/DataArray').reshape(-1, 3).tolist()
    indices = data('.//Lines/DataArray[@Name="connectivity"]').tolist()
    offsets = data('.//Lines/DataArray[@Name="offsets"]').tolist()
    start = 0
    lines = []
    for end in offsets:
        if end < start + 2 or end > len(indices):
            raise ValueError("invalid line offsets")
        line = indices[start:end]
        if any(i < 0 or i >= len(points) for i in line):
            raise ValueError("invalid point index")
        lines.append(line)
        start = end
    if start != len(indices):
        raise ValueError("unconsumed line indices")
    descriptor = os.open(args.new_reference, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    with os.fdopen(descriptor, "w") as f:
        json.dump({"points": points, "lines": lines}, f, allow_nan=False, separators=(",", ":"))
    print(f"Independent fixture decoder wrote {len(points)} points and {len(lines)} lines locally.")


if __name__ == "__main__":
    main()
