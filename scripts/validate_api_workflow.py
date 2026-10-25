#!/usr/bin/env python3
"""Exercise the real local HTTP server with a synthetic mesh; freeze provenance.

Build first: cargo build --release -p hemo-api --locked
No external service, patient data or public deployment is used.
"""
import argparse
import datetime
import hashlib
import http.client
import json
import math
import os
from pathlib import Path
import platform
import re
import resource
import secrets
import signal
import subprocess
import time
import uuid


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def synthetic_stl():
    points = []
    for j in range(25):
        s = j / 24
        radius = 0.0015 - 0.0005 * math.sin(math.pi * s) ** 2
        points.extend((radius * math.cos(math.tau * i / 16),
                       radius * math.sin(math.tau * i / 16), 0.04 * s) for i in range(16))
    lines = ["solid synthetic"]
    for j in range(24):
        for i in range(16):
            a, b = j * 16 + i, j * 16 + (i + 1) % 16
            for triangle in [(a, b, b + 16), (a, b + 16, a + 16)]:
                lines.extend(["facet normal 0 0 0", "outer loop"])
                lines.extend("vertex " + " ".join(format(v, ".17g") for v in points[p]) for p in triangle)
                lines.extend(["endloop", "endfacet"])
    lines.append("endsolid synthetic")
    return "\n".join(lines).encode()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("data/api-validation/workflow.json"))
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = root / "target/release/hemo-api"
    if not binary.is_file():
        parser.error("build the release server first")
    sources = [root / "Cargo.toml", root / "Cargo.lock", root / "docs/openapi.json", Path(__file__).resolve()]
    for crate in (root / "crates").iterdir():
        sources.append(crate / "Cargo.toml")
        for folder in ["src", "tests", "examples"]:
            for extension in ["*.rs", "*.wgsl"]:
                sources.extend((crate / folder).rglob(extension))
    hashes = {str(p.relative_to(root)): digest(p) for p in sorted(sources)}
    binary_hash = digest(binary)
    run_dir = root / "data/api-validation/runs" / str(uuid.uuid4())
    run_dir.mkdir(parents=True)
    token, owner = secrets.token_hex(32), str(uuid.uuid4())
    environment = dict(os.environ, HEMO_API_TOKEN=token, HEMO_OWNER_ID=owner,
                       HEMO_BIND_ADDRESS="127.0.0.1:0", HEMO_DATA_DIRECTORY=str(run_dir))
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.monotonic()
    process = subprocess.Popen([str(binary)], cwd=root, env=environment, stdout=subprocess.PIPE,
                               stderr=subprocess.PIPE, text=True)
    calls = []
    try:
        # Reading a startup line is bounded by a selector; the server never logs credentials.
        import selectors
        selector = selectors.DefaultSelector()
        selector.register(process.stderr, selectors.EVENT_READ)
        if not selector.select(15):
            raise RuntimeError("server did not become ready")
        startup = process.stderr.readline()
        selector.close()
        match = re.search(r"listening on 127\.0\.0\.1:(\d+);", startup)
        if not match:
            raise RuntimeError("server startup failed")
        port = int(match[1])

        def request(method, path, expected=200, body=None, headers=None, authenticated=True, decode=True):
            conn = http.client.HTTPConnection("127.0.0.1", port, timeout=60)
            sent = dict(headers or {})
            if authenticated:
                sent["Authorization"] = "Bearer " + token
            if isinstance(body, dict):
                body = json.dumps(body).encode()
                sent["Content-Type"] = "application/json"
            then = time.monotonic()
            conn.request(method, path, body=body, headers=sent)
            response = conn.getresponse()
            data = response.read()
            assert response.status == expected, (path, response.status, data[:300])
            assert response.getheader("X-Hemo-Data-Policy") == "individual-cases-v1"
            calls.append({"method": method, "path": path, "status": response.status,
                          "response_bytes": len(data), "wall_seconds": time.monotonic() - then})
            conn.close()
            return json.loads(data) if decode else data

        contract = request("GET", "/v1/openapi.json", authenticated=False, decode=False)
        parsed_contract = json.loads(contract)
        assert parsed_contract == json.loads((root / "docs/openapi.json").read_text())
        assert parsed_contract["openapi"] == "3.1.1"
        contract_hash = hashlib.sha256(contract).hexdigest()
        (run_dir / "openapi.json").write_bytes(contract)
        policy = request("GET", "/v1/data-policy", authenticated=False)
        assert parsed_contract["x-hemo-data-policy"] == policy
        request("POST", "/v1/twins", expected=428)
        options = {"mesh_format": "stl", "geometry_units": "metres", "inlet_boundary": 0,
                   "data_origin": "synthetic_fixture", "wall": {"young_modulus_pa": 300000.0,
                   "thickness_mm": 0.2, "poisson_ratio": 0.5}, "inflow": {"kind": "constant_cardiac_output"},
                   "venous_pressure_mmhg": 5.0, "proximal_resistance_fraction": 0.1}
        clinical = {"systolic_bp_mmhg": 120, "diastolic_bp_mmhg": 80, "heart_rate_bpm": 70,
                    "cardiac_output_l_min": 0.5, "cardiac_output_origin": "estimated"}
        mesh = synthetic_stl()
        fields = [("options", json.dumps(options).encode()), ("clinical", json.dumps(clinical).encode()), ("mesh", mesh)]
        body = b"".join(b"--workflow-boundary\r\nContent-Disposition: form-data; name=\"" + name.encode()
                        + b"\"; filename=\"synthetic-only.stl\"\r\n\r\n" + value + b"\r\n" for name, value in fields)
        body += b"--workflow-boundary--\r\n"
        created = request("POST", "/v1/twins", expected=201, body=body,
                          headers={"Content-Type": "multipart/form-data; boundary=workflow-boundary",
                                   "X-Hemo-Data-Policy-Ack": policy["version"]})
        twin = created["twin_id"]
        prefix = "/v1/twins/" + twin
        run_body = {"solver": "wave1d", "duration_seconds": 0.01, "sample_interval_seconds": 0.002}
        baseline = request("POST", prefix + "/simulate", body=run_body)
        request("POST", prefix + "/simulate", expected=501, body=dict(run_body, solver="neural3d"))
        revised = request("POST", prefix + "/intervene", body={"interventions": [{"kind": "occlude", "branch_id": 0,
                          "restriction": {"kind": "resistance_multiplier", "multiplier": 4.0}}]})
        assert revised["revision_id"] != created["revision_id"]
        result = request("POST", prefix + "/simulate", body=run_body)
        frames = request("GET", prefix + "/result")
        assert len(frames["frames"]) == result["frame_count"] == 6
        assert result["revision_id"] == revised["revision_id"]
        glb = request("GET", prefix + "/geometry", decode=False)
        assert glb[:4] == b"glTF"
        closed = request("DELETE", prefix)
        retry = request("DELETE", prefix)
        assert closed["state"] == retry["state"]
        receipt = closed["state"]["receipt"]
        case_id = receipt["case_id"]
        assert case_id != twin
        public = request("GET", "/v1/dataset/cases/" + case_id, authenticated=False, decode=False)
        index = request("GET", "/v1/dataset/cases", authenticated=False)
        schema = request("GET", "/v1/dataset/schema", authenticated=False)
        assert index["cases"] == [case_id]
        assert json.loads(public)["origin"] == "synthetic_fixture"
        assert json.loads(public)["simulations"][0]["solver"] == "wave1d"
        assert all(value.encode() not in public for value in [twin, owner, token, "synthetic-only.stl"])
        assert hashlib.sha256(public).hexdigest() == receipt["sha256"] and len(public) == receipt["bytes"]
        assert (run_dir / "dataset" / (case_id + ".json")).read_bytes() == public
        assert len(list((run_dir / "dataset").iterdir())) == 1 and not list((run_dir / "outbox").iterdir())
        assert not list((run_dir / "checkpoints").glob("*.json"))
        process.send_signal(signal.SIGTERM)
        stdout, stderr = process.communicate(timeout=15)
        assert process.returncode == 0 and not stdout
        assert token not in startup + stderr and owner not in startup + stderr
    finally:
        if process.poll() is None:
            process.kill()
            process.communicate()
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    if digest(binary) != binary_hash or any(digest(root / name) != value for name, value in hashes.items()):
        raise RuntimeError("source/binary changed during workflow; discard record")
    record = {
        "schema": "hemo-api-workflow-validation-v1",
        "served_openapi_sha256": contract_hash, "served_openapi_matches_export": True,
        "recorded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
        "data_kind": "synthetic", "external_publication": False, "calls": calls, "policy": policy,
        "baseline_run": baseline, "revised_run": result, "receipt": receipt, "case": json.loads(public),
        "public_schema_id": schema.get("$schema"), "mesh_sha256": hashlib.sha256(mesh).hexdigest(),
        "glb_sha256": hashlib.sha256(glb).hexdigest(), "local_run_directory": str(run_dir.relative_to(root)),
        "outbox_empty": True, "repeat_delete_same_receipt": True, "sigterm_exit_code": process.returncode,
        "binary_sha256": binary_hash, "source_sha256": hashes,
        "process": {"wall_seconds": time.monotonic() - start, "user_cpu_seconds": after.ru_utime - before.ru_utime,
                    "system_cpu_seconds": after.ru_stime - before.ru_stime, "peak_rss_bytes": after.ru_maxrss * 1024},
        "host": {"os": platform.system(), "architecture": platform.machine()},
        "limitations": ["Synthetic loopback HTTP and local storage only; no hosted dataset or patient study.",
                        "1D solver only; 3D fields and clinical accuracy are not established.",
                        "One uncontrolled timing observation, not a throughput or latency benchmark.",
                        "Active-checkpoint SIGKILL recovery is tested separately; raw-session restoration and complete memory erasure are not provided.",
                        "Build the release server immediately before recording; hashes describe files at run time."],
    }
    output = args.output if args.output.is_absolute() else root / args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps({"output": str(output), "http_calls": len(calls), "receipt": receipt, "outbox_empty": True}, indent=2))


if __name__ == "__main__":
    main()
