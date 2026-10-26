#!/usr/bin/env python3
"""Independent lumped surface-vector weights for prescribed boundary fluxes."""
import argparse
import hashlib
import json
import platform
from pathlib import Path

import numpy as np


def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    d = json.loads(args.input.read_text())
    assert d["schema"] == "hemo-volume-flow-boundary-workflow-v1"
    errors = {}

    def compare(name, actual, expected, atol=1e-12):
        a, b = np.asarray(actual), np.asarray(expected)
        assert a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(), name
        np.testing.assert_allclose(a, b, rtol=2e-12, atol=atol, err_msg=name)
        errors[name] = float(np.max(np.abs(a-b)))

    positions = np.asarray(d["positions_m"])
    faces = np.asarray([f["vertices"] for f in d["boundary"]])
    triangles = positions[faces]
    cross = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    areas = np.linalg.norm(cross, axis=1)/2
    normals = cross/(2*areas[:, None])
    compare("face areas", [f["area_m2"] for f in d["boundary"]], areas, 1e-19)
    compare("face normals", [f["outward_normal"] for f in d["boundary"]], normals)
    owners = np.asarray([f["cell"] for f in d["boundary"]])
    centres = positions[np.asarray(d["cells"])].mean(axis=1)
    assert np.all(np.einsum("ij,ij->i", normals, triangles.mean(axis=1)-centres[owners]) > 0)
    labels = [f["role"] for f in d["boundary"]]
    port_mask = np.asarray([r["kind"] == "port" and r["id"] == d["port_id"] for r in labels])
    ids = np.asarray(d["vertex_ids"])
    assert np.array_equal(ids, np.unique(faces[port_mask]))
    lookup = {int(vertex): i for i, vertex in enumerate(ids)}
    weights = np.zeros((len(ids), 3))
    for face, area, normal in zip(faces[port_mask], areas[port_mask], normals[port_mask]):
        for vertex in face:
            weights[lookup[int(vertex)]] += area*normal/3
    raw = {n["vertex"]: n["shape"] for n in d["input_shape"]}
    assert len(raw) == len(ids) and set(raw) == set(ids.tolist())
    raw = np.asarray([raw[int(i)] for i in ids])
    expected_shape = raw / np.linalg.norm(raw, axis=1).max()
    shape = np.asarray(d["normalized_shape"])
    compare("normalized shape", shape, expected_shape)
    normalization = np.sum(weights*shape)
    compare("normal flux area", d["normal_flux_area_m2"], normalization, 1e-19)
    compare("analytic planar profile normalization", normalization, -1.6e-5*(2/3)*(1-1/16), 1e-19)
    assert abs(normalization)/areas[port_mask].sum() >= d["limits"]["minimum_flux_efficiency"]

    # Constraint incidences use all exterior faces, including adjacent roles.
    zero_nodes = set()
    symmetry = []
    for face, normal, role in zip(faces, normals, labels):
        for vertex in face:
            if int(vertex) not in lookup:
                continue
            i = lookup[int(vertex)]
            if role["kind"] == "wall" or (role["kind"] == "port" and role["id"] != d["port_id"]):
                zero_nodes.add(i)
            elif role["kind"] == "symmetry":
                symmetry.append((i, normal))
    assert np.array_equal(shape[sorted(zero_nodes)], np.zeros((len(zero_nodes), 3)))
    symmetry_peak = max(abs(shape[i] @ n) for i, n in symmetry)
    compare("symmetry normalized component", d["maximum_symmetry_normal_component"], symmetry_peak)
    assert symmetry_peak <= d["limits"]["symmetry_normal_tolerance"]

    def validate_trace(name, trace):
        velocity = np.asarray(trace["velocity_m_s"])
        requested = trace["requested_outward_flow_m3_s"]
        compare(name+".velocity", velocity, expected_shape*(requested/normalization))
        flux = np.sum(velocity*weights)
        compare(name+".reported flux", trace["achieved_outward_flow_m3_s"], flux, 1e-18)
        compare(name+".requested flux", flux, requested, 1e-18)
        maximum = np.linalg.norm(velocity, axis=1).max()
        compare(name+".peak speed", trace["maximum_speed_m_s"], maximum)
        assert maximum <= d["limits"]["maximum_speed_m_s"]
        assert np.array_equal(velocity[sorted(zero_nodes)], np.zeros((len(zero_nodes), 3)))
        peak = max(abs(velocity[i] @ n) for i, n in symmetry)
        assert peak <= abs(requested/normalization)*d["limits"]["symmetry_normal_tolerance"]+1e-14

    for index, trace in enumerate(d["requests"]):
        validate_trace(f"request{index}", trace)
    assert [t["requested_outward_flow_m3_s"] for t in d["requests"]] == [-2e-6, 0., 2e-6]
    assert len(d["circulation_runs"]) == 2
    for run_id, run in enumerate(d["circulation_runs"]):
        samples = run["samples"]
        assert len(samples) == 21
        compare(f"run{run_id}.times", [s["time_s"] for s in samples], np.linspace(0, 0.2, 21))
        for index, sample in enumerate(samples):
            assert sample["source_network_node"] == 1
            trace = sample["prescription"]
            assert trace["requested_outward_flow_m3_s"] == -sample["source_outward_flow_m3_s"]
            validate_trace(f"run{run_id}.sample{index}", trace)
    result = {
        "schema": "hemo-volume-flow-boundary-independent-v1", "passed": True,
        "input_sha256": sha(args.input), "validator_sha256": sha(__file__),
        "python": platform.python_version(), "numpy": np.__version__,
        "checks": len(errors), "maximum_absolute_errors": errors,
        "circulation_driven_samples": 42, "prescriptions_verified": 45,
        "full_coupling_complete": False, "scientific_acceptance": False,
        "scope": "Independent surface-vector weights verify instantaneous kinematic flux transfer. Native circulation is the input source, not independently revalidated by this script. No 3D solution or time-integrated conservation claim.",
    }
    with args.output.open("x") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(json.dumps({"passed": True, "checks": len(errors), "prescriptions": 45}))


if __name__ == "__main__":
    main()
