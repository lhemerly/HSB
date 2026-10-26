#!/usr/bin/env python3
"""Independent P1 boundary moments, normals and analytic channel integrals."""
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
    document = json.loads(args.input.read_text())
    assert document["schema"] == "hemo-volume-ports-workflow-v1"
    errors = {}

    def compare(name, actual, expected, atol=1e-12):
        a, b = np.asarray(actual), np.asarray(expected)
        assert a.shape == b.shape and np.isfinite(a).all() and np.isfinite(b).all(), name
        np.testing.assert_allclose(a, b, atol=atol, rtol=2e-12, err_msg=name)
        errors[name] = float(np.max(np.abs(a-b)))

    positions = np.asarray(document["positions_m"])
    faces = np.asarray([f["vertices"] for f in document["boundary"]])
    triangles = positions[faces]
    cross = np.cross(triangles[:, 1]-triangles[:, 0], triangles[:, 2]-triangles[:, 0])
    area = np.linalg.norm(cross, axis=1)/2
    normals = cross/(2*area[:, None])
    compare("face areas", [f["area_m2"] for f in document["boundary"]], area, 1e-19)
    compare("face normals", [f["outward_normal"] for f in document["boundary"]], normals)
    # Verify the computed normals face away from the owning tetrahedron.
    cells = np.asarray(document["cells"])
    centres = positions[cells].mean(axis=1)
    owners = np.asarray([f["cell"] for f in document["boundary"]])
    assert np.all(np.einsum("ij,ij->i", normals, triangles.mean(axis=1)-centres[owners]) > 0)
    labels = [f["role"] for f in document["boundary"]]
    for case in document["cases"]:
        name = case["name"]
        velocity = np.asarray(case["velocity_m_s"])
        pressure = np.asarray(case["pressure_pa"])
        uf, pf = velocity[faces], pressure[faces]
        un = np.einsum("fij,fj->fi", uf, normals)
        q = area*un.mean(axis=1)
        # Analytic barycentric second moments, independent of Rust's midpoint rule.
        power = area/12 * (pf.sum(axis=1)*un.sum(axis=1) + (pf*un).sum(axis=1))
        assert [p["id"] for p in case["ports"]] == [7, 90]
        for port in case["ports"]:
            mask = np.asarray([r["kind"] == "port" and r["id"] == port["id"] for r in labels])
            prefix = f"{name}.port{port['id']}"
            compare(prefix+".area", port["area_m2"], area[mask].sum(), 1e-19)
            compare(prefix+".flow", port["outward_flow_m3_s"], q[mask].sum(), 1e-20)
            compare(prefix+".pressure", port["area_mean_pressure_pa"], np.average(pf[mask].mean(axis=1), weights=area[mask]), 1e-10)
            compare(prefix+".pressure power", port["outward_pressure_power_w"], power[mask].sum(), 1e-15)
        for role in ["wall", "symmetry"]:
            mask = np.asarray([r["kind"] == role for r in labels])
            compare(name+"."+role+".flow", case[role]["outward_flow_m3_s"], q[mask].sum(), 1e-20)
            compare(name+"."+role+".max normal speed", case[role]["maximum_nodal_normal_speed_m_s"], np.abs(un[mask]).max())
        compare(name+".net flow", case["net_outward_flow_m3_s"], q.sum(), 1e-20)
        compare(name+".net pressure power", case["net_outward_pressure_power_w"], power.sum(), 1e-15)

        if name in ["uniform", "reversed"]:
            sign = 1 if name == "uniform" else -1
            compare(name+".analytic pressure power", case["net_outward_pressure_power_w"], -sign*0.0032, 1e-15)
        if name == "counterflow":
            expected = 1e6*0.004*(2*0.002**3/3)
            for port, sign in zip(case["ports"], [1, -1]):
                compare(f"counterflow.port{port['id']}.analytic power", port["outward_pressure_power_w"], sign*expected, 1e-18)
                compare(f"counterflow.port{port['id']}.zero net flow", port["outward_flow_m3_s"], 0., 1e-23)
    result = {
        "schema": "hemo-volume-ports-independent-v1", "passed": True,
        "input_sha256": sha(args.input), "validator_sha256": sha(__file__),
        "python": platform.python_version(), "numpy": np.__version__,
        "checks": len(errors), "maximum_absolute_errors": errors,
        "scientific_acceptance": False, "full_coupling_complete": False,
        "scope": "Explicit SI synthetic boundary data; analytic barycentric moments and normals, no trained or patient model.",
    }
    with args.output.open("x") as handle:
        json.dump(result, handle, indent=2)
        handle.write("\n")
    print(json.dumps({"passed": True, "checks": len(errors)}))


if __name__ == "__main__":
    main()
