#!/usr/bin/env python3
"""Opt-in VMR/VMTK anatomical fixture comparison; requires NumPy, no VTK.

The fixture is outside the ordinary test suite. It is downloaded only with
--download, kept under ignored data/, and never sent to the retained dataset.
Reference paths are another algorithm's outputs, not clinical ground truth.
"""
import argparse
import base64
import hashlib
import json
import platform
from pathlib import Path
import resource
import struct
import subprocess
import sys
import time
import urllib.request
import xml.etree.ElementTree as ET
import zlib

import numpy as np

COMMIT = "01f8e7d8dbe093a389147100177c0e3eab4e63ae"
FILES = {
    "vmr-README-COPYRIGHT.txt": "cdee83acc36c86d5a07a40a7fdc056ecdd4c008b3d43dc5a9a5edc60b9fe538c",
    "vmr-0159-aorta-surface.vtp": "35d02bddf49c573a3caa670103f60e20c8c91bf5e7a246b1a1ad8fa6af971be3",
    "vmr-0159-aorta-centerline.vtp": "b634308ba43ddcaec832cfec27b66ea5c71e8e27bbef4f31df5496f3903dbadd",
}
SCALE = 0.01  # Explicit SimVascular default-cm interpretation; see report caveat.


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def reader(path):
    """Read only this pinned fixture's compressed appended VTP numeric arrays."""
    root = ET.fromstring(path.read_bytes())
    assert root.attrib["header_type"] == "UInt32"
    assert root.attrib["byte_order"] == "LittleEndian"
    assert root.attrib["compressor"] == "vtkZLibDataCompressor"
    appended = "".join(root.find("AppendedData").itertext()).strip()[1:]

    def array(xpath):
        node = root.find(xpath)
        text = appended[int(node.attrib["offset"]):]
        count, block, last = struct.unpack("<III", base64.b64decode(text[:16]))
        header_chars = 4 * ((4 * (3 + count) + 2) // 3)
        header = base64.b64decode(text[:header_chars])
        sizes = struct.unpack("<" + "I" * count, header[12:])
        payload = base64.b64decode(text[header_chars:header_chars + 4 * ((sum(sizes) + 2) // 3)])
        chunks, at = [], 0
        for size in sizes:
            chunks.append(zlib.decompress(payload[at:at + size]))
            at += size
        data = b"".join(chunks)
        assert len(data) == (count - 1) * block + last
        dtype = {"Float32": "<f4", "Float64": "<f8", "Int64": "<i8", "Int32": "<i4"}[node.attrib["type"]]
        return np.frombuffer(data, dtype=dtype)

    return array


def distances(points, vertices, edges):
    a = vertices[edges[:, 0]]
    d = vertices[edges[:, 1]] - a
    squared = (d * d).sum(axis=1)
    nonzero = squared > 0
    a, d, squared = a[nonzero], d[nonzero], squared[nonzero]
    result = []
    for start in range(0, len(points), 64):
        delta = points[start:start + 64, None, :] - a[None, :, :]
        t = np.clip((delta * d[None, :, :]).sum(axis=2) / squared, 0, 1)
        distance = np.sqrt(((delta - t[:, :, None] * d[None, :, :]) ** 2).sum(axis=2)).min(axis=1)
        result.extend(distance.tolist())
    return np.asarray(result)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--download", action="store_true")
    parser.add_argument("--directory", type=Path, default=Path("data/reference/vmr-0159"))
    parser.add_argument("--binary", type=Path, default=Path("target/release/examples/extract_centerlines"))
    args = parser.parse_args()
    args.directory.mkdir(parents=True, exist_ok=True)
    for name, digest in FILES.items():
        path = args.directory / name
        if not path.exists() and args.download:
            url = f"https://raw.githubusercontent.com/vmtk/vmtk-test-data/{COMMIT}/input/{name}"
            with urllib.request.urlopen(url, timeout=30) as response:
                contents = response.read(5_000_001)
            if len(contents) > 5_000_000 or hashlib.sha256(contents).hexdigest() != digest:
                raise ValueError("fixture download does not match pinned digest")
            path.write_bytes(contents)
        if not path.exists() or sha(path) != digest:
            raise ValueError(f"missing or changed fixture: {name}; pass --download to fetch absent files")

    surface = reader(args.directory / "vmr-0159-aorta-surface.vtp")
    points = surface(".//Points/DataArray").reshape(-1, 3).astype(float)
    triangles = surface('.//Polys/DataArray[@Name="connectivity"]').reshape(-1, 3)
    face_ids = surface('.//CellData/DataArray[@Name="ModelFaceID"]')
    # The pinned surface has four wall face groups and five planar cap groups.
    # Verify their geometry before removing the artificial closing faces.
    cap_error = {}
    for face in range(5, 10):
        cap = points[np.unique(triangles[face_ids == face])]
        center = cap.mean(axis=0)
        _, _, vectors = np.linalg.svd(cap - center, full_matrices=False)
        error = np.abs((cap - center) @ vectors[-1]).max()
        if error * SCALE > 1e-7:
            raise ValueError("fixture cap is not planar within declared tolerance")
        cap_error[str(face)] = float(error * SCALE)
    wall = triangles[face_ids <= 4]
    prepared = args.directory / "aorta-wall-metres.vtp"
    with prepared.open("w") as output:
        output.write(f'<VTKFile type="PolyData" byte_order="LittleEndian"><PolyData><Piece NumberOfPoints="{len(points)}" NumberOfPolys="{len(wall)}">\n')
        output.write('<Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">\n')
        np.savetxt(output, points * SCALE, fmt="%.17g")
        output.write('</DataArray></Points><Polys><DataArray type="Int64" Name="connectivity" format="ascii">\n')
        np.savetxt(output, wall, fmt="%d")
        output.write('</DataArray><DataArray type="Int64" Name="offsets" format="ascii">\n')
        np.savetxt(output, np.arange(1, len(wall) + 1) * 3, fmt="%d")
        output.write('</DataArray></Polys></Piece></PolyData></VTKFile>\n')

    reference = reader(args.directory / "vmr-0159-aorta-centerline.vtp")
    reference_points = reference('.//Points/DataArray').reshape(-1, 3).astype(float) * SCALE
    radii = reference('.//PointData/DataArray[@Name="MaximumInscribedSphereRadius"]') * SCALE
    connectivity = reference('.//Lines/DataArray[@Name="connectivity"]')
    offsets = reference('.//Lines/DataArray[@Name="offsets"]')
    paths, previous = [], 0
    for end in offsets:
        paths.append(connectivity[previous:end])
        previous = end
    roots = reference_points[[p[0] for p in paths]]
    assert np.ptp(roots, axis=0).max() < 1e-9
    inspect = subprocess.run([str(args.binary), str(prepared), "1"], check=True, text=True, capture_output=True, timeout=30)
    ports = json.loads(inspect.stdout)["ports"]
    assert len(ports) == 5
    source = min(ports, key=lambda p: np.linalg.norm(np.array(p["mean_position_m"]) - roots[0]))["id"]
    output = args.directory / "extracted-centerlines.json"
    print(json.dumps({"phase": "extract", "wall_triangles": len(wall), "source_boundary": source}), flush=True)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    started = time.monotonic()
    run = subprocess.run([str(args.binary), str(prepared), "1", str(source), str(output), "1e-7"], text=True, capture_output=True, timeout=300)
    wall_seconds = time.monotonic() - started
    usage = resource.getrusage(resource.RUSAGE_CHILDREN)
    (args.directory / "extraction.stdout.txt").write_text(run.stdout)
    (args.directory / "extraction.stderr.txt").write_text(run.stderr)
    if run.returncode:
        raise RuntimeError(f"centerline extraction failed: {run.stderr.strip()}")
    extracted = json.loads(output.read_text())
    nodes = np.asarray([n["position_m"] for n in extracted["graph"]["nodes"]])
    edges = np.asarray([(a, b) for branch in extracted["graph"]["branches"] for a, b in zip(branch["nodes"], branch["nodes"][1:])])
    reference_edges = np.asarray([(a, b) for path in paths for a, b in zip(path, path[1:])])
    to_reference = distances(nodes, reference_points, reference_edges)
    from_reference = distances(reference_points, nodes, edges)
    metrics = {
        "reference_repository": "https://github.com/vmtk/vmtk-test-data", "commit": COMMIT,
        "inputs_sha256": FILES, "prepared_wall_sha256": sha(prepared), "extraction_sha256": sha(output),
        "units": "metres under an explicit 0.01 conversion from SimVascular default cm; per-file unit metadata is absent",
        "unit_interpretation_source": "https://github.com/SimVascular/svMorph#unit-system-cm-vs-mm",
        "preparation": "Remove ModelFaceID 5..9 planar caps, preserve every wall triangle and coordinate; no remeshing, decimation or jitter",
        "cap_planarity_max_m": cap_error, "elapsed_seconds": extracted["elapsed_seconds"], "stats": extracted["stats"],
        "process_wall_seconds": wall_seconds, "process_user_seconds": usage.ru_utime - before.ru_utime,
        "process_system_seconds": usage.ru_stime - before.ru_stime,
        "child_peak_rss_platform_units": usage.ru_maxrss, "rss_unit": "KiB on Linux; includes preceding inspect child peak if higher",
        "platform": platform.platform(), "binary_sha256": sha(args.binary),
        "runtime_sources_sha256": {str(p): sha(p) for p in sorted([Path("Cargo.toml"), Path("Cargo.lock"), *Path("crates/hemo-core/src").rglob("*.rs"), *Path("crates/hemo-geom/src").rglob("*.rs"), *Path("crates/hemo-io/src").rglob("*.rs"), Path("crates/hemo-io/examples/extract_centerlines.rs")])},
        "graph_sha256": hashlib.sha256(json.dumps(extracted["graph"],sort_keys=True,separators=(",", ":")).encode()).hexdigest(),
        "branches": len(extracted["graph"]["branches"]), "target_count": len(extracted["terminals"]["targets"]),
        "extracted_to_reference_mean_m": float(to_reference.mean()), "extracted_to_reference_p95_m": float(np.quantile(to_reference, .95)),
        "reference_to_extracted_mean_m": float(from_reference.mean()), "reference_to_extracted_p95_m": float(np.quantile(from_reference, .95)),
        "reference_to_extracted_p95_relative_local_radius": float(np.quantile(from_reference / radii, .95)),
        "interpretation": "Cross-algorithm geometric comparison on one public anatomical surface. No clinical ground truth, VMTK parity certification, or clinical accuracy claim.",
        "data_terms": "vmr-README-COPYRIGHT.txt; reference https://www.vascularmodel.com/ and Wilson et al., J Med Devices 7(4), 040923, doi:10.1115/1.4025983",
    }
    (args.directory / "comparison.json").write_text(json.dumps(metrics, indent=2) + "\n")
    print(json.dumps(metrics, indent=2))


if __name__ == "__main__":
    try:
        main()
    except Exception as error:
        print(str(error), file=sys.stderr)
        sys.exit(1)
