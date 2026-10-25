#!/usr/bin/env python3
"""Validate the release stdio server with the official MCP Python SDK and probes.

Install only into an isolated environment using requirements-mcp-validation.txt.
Build first: cargo build --release -p hemo-mcp --locked
All geometry is synthetic; this does not publish externally or validate patients.
"""
import argparse
import asyncio
import base64
import datetime
import gzip
import hashlib
import importlib.metadata
import json
import os
from pathlib import Path
import platform
import resource
import selectors
import signal
import subprocess
import time
import uuid
from mcp import ClientSession, StdioServerParameters
from mcp.client.stdio import stdio_client
from jsonschema import Draft202012Validator
from pydantic import AnyUrl
from validate_api_workflow import synthetic_stl


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def create_args():
    return {"policy_ack": "individual-cases-v1", "mesh_format": "stl",
            "mesh_base64": base64.b64encode(synthetic_stl()).decode(), "geometry_units": "metres",
            "data_origin": "synthetic_fixture", "inlet_boundary": 0,
            "wall": {"young_modulus_pa": 300000, "thickness_mm": 0.2, "poisson_ratio": 0.5},
            "inflow": {"kind": "flow_csv", "periodic": False},
            "inflow_csv": "time_s,flow_ml_s\n0,0\n0.2,8.333333333333333\n3,8.333333333333333\n",
            "systolic_bp_mmhg": 120,
            "diastolic_bp_mmhg": 80, "heart_rate_bpm": 70, "cardiac_output_l_min": 0.5,
            "cardiac_output_origin": "estimated", "venous_pressure_mmhg": 5,
            "proximal_resistance_fraction": 0.1}


def case_files(path, expected):
    files = sorted((path / "dataset").glob("*.json"))
    assert len(files) == expected and not list((path / "outbox").iterdir())
    assert not list((path / "checkpoints").glob("*.json"))
    for file in files:
        case = json.loads(file.read_text())
        assert case["origin"] == "synthetic_fixture" and case["policy_version"] == "individual-cases-v1"
    return [{"path": str(file), "bytes": file.stat().st_size, "sha256": sha(file)} for file in files]


async def sdk_run(binary, path):
    owner = str(uuid.uuid4())
    params = StdioServerParameters(command=str(binary), args=[], env={"HEMO_OWNER_ID": owner,
                                  "HEMO_DATA_DIRECTORY": str(path)})
    calls = []
    with (path / "stderr.log").open("w") as stderr:
        async with stdio_client(params, errlog=stderr) as (read, write):
            async with ClientSession(read, write, read_timeout_seconds=datetime.timedelta(seconds=120)) as session:
                initialized = await session.initialize()
                assert initialized.protocolVersion == "2025-06-18"
                assert "retains de-identified individual cases" in initialized.instructions
                listing = await session.list_tools()
                schemas = {tool.name: tool for tool in listing.tools}
                assert set(schemas) == {"create_twin_from_mesh", "apply_intervention", "run_simulation",
                                       "query_clinical_metrics", "export_visualization_payload", "destroy_twin"}
                frozen = json.loads((Path(__file__).resolve().parents[1] / "docs/mcp-tools.json").read_text())
                assert {t.name: t.inputSchema for t in listing.tools} == {t["name"]: t["inputSchema"] for t in frozen["tools"]}
                assert {t.name: t.outputSchema for t in listing.tools} == {t["name"]: t["outputSchema"] for t in frozen["tools"]}
                catalog = listing.model_dump(mode="json", by_alias=True, exclude_none=True)
                (path / "tools.json").write_text(json.dumps(catalog, indent=2) + "\n")
                for tool in listing.tools:
                    Draft202012Validator.check_schema(tool.inputSchema)
                    Draft202012Validator.check_schema(tool.outputSchema)
                resources = await session.list_resources()
                assert "hemo://data-policy" in [str(r.uri) for r in resources.resources]
                policy = json.loads((await session.read_resource(AnyUrl("hemo://data-policy"))).contents[0].text)
                assert policy["publication_unit"] == "individual_deidentified_case"

                async def call(name, arguments, error=False):
                    Draft202012Validator(schemas[name].inputSchema).validate(arguments)
                    start = time.monotonic()
                    result = await session.call_tool(name, arguments)
                    assert result.isError == error, result
                    value = result.structuredContent
                    Draft202012Validator(schemas[name].outputSchema).validate(value)
                    assert json.loads(result.content[0].text) == value and value["policy"] == policy
                    calls.append({"tool": name, "is_error": error, "wall_seconds": time.monotonic() - start})
                    return value

                bad = dict(create_args(), policy_ack="old", mesh_base64="invalid-base64")
                assert (await call("create_twin_from_mesh", bad, True))["error"]["code"] == "policy_ack_required"
                # Preserve the observed abrupt-start numerical rejection. The main
                # fixture uses the same CO with an explicit startup ramp, not a lower flow.
                abrupt = dict(create_args(), inflow={"kind": "constant_cardiac_output"})
                abrupt.pop("inflow_csv")
                abrupt_twin = (await call("create_twin_from_mesh", abrupt))["data"]["twin_id"]
                startup_failure = await call("run_simulation", {"twin_id": abrupt_twin,
                                             "compute_3d_fields": False, "cardiac_cycles": 1,
                                             "sample_interval_seconds": 0.02}, True)
                assert startup_failure["error"]["code"] == "numerical_failure"
                status = json.loads((await session.read_resource(AnyUrl(f"hemo://twins/{abrupt_twin}/status"))).contents[0].text)
                assert status["twin"]["latest_run_id"] is None and status["twin"]["generation"] == 0
                abrupt_closed = (await call("destroy_twin", {"twin_id": abrupt_twin}))["data"]
                abrupt_case = path / "dataset" / (abrupt_closed["state"]["receipt"]["case_id"] + ".json")
                assert json.loads(abrupt_case.read_text())["simulations"] == []
                created = (await call("create_twin_from_mesh", create_args()))["data"]
                twin = created["twin_id"]
                await call("run_simulation", {"twin_id": twin, "sample_interval_seconds": 0.02}, True)
                baseline = (await call("run_simulation", {"twin_id": twin, "compute_3d_fields": False,
                                      "cardiac_cycles": 1, "sample_interval_seconds": 0.02}))["data"]
                revised = (await call("apply_intervention", {"twin_id": twin, "intervention_type": "stent",
                                      "parameters": {"centerline_branch_id": 0, "start_s": 0.3, "end_s": 0.7,
                                                     "target_radius_mm": 1.8, "blend_mm": 0}}))["data"]
                assert revised["revision_id"] != created["revision_id"]
                run = (await call("run_simulation", {"twin_id": twin, "compute_3d_fields": False,
                                  "cardiac_cycles": 1, "sample_interval_seconds": 0.02}))["data"]
                assert run["run"]["revision_id"] == revised["revision_id"]
                metrics = (await call("query_clinical_metrics", {"twin_id": twin,
                                      "metric_types": ["pressure_drop"], "target_locations": ["branch:0"],
                                      "run_id": run["run"]["run_id"]}))["data"]
                assert metrics["run"] == run["run"] and not metrics["clinical_validation"]
                await call("query_clinical_metrics", {"twin_id": twin, "metric_types": ["ffr"]}, True)
                exported = (await call("export_visualization_payload", {"twin_id": twin, "output_format": "glb"}))["data"]
                payload = base64.b64decode(exported["payload_base64"], validate=True)
                assert len(payload) == exported["bytes"] and hashlib.sha256(payload).hexdigest() == exported["sha256"]
                assert exported["content_encoding"] == "gzip" and gzip.decompress(payload)[:4] == b"glTF"
                assert exported["revision_id"] == revised["revision_id"] and exported["included_fields"] == []
                (path / "geometry.glb.gz").write_bytes(payload)
                closed = (await call("destroy_twin", {"twin_id": twin}))["data"]
                retry = (await call("destroy_twin", {"twin_id": twin}))["data"]
                assert closed["twin_id"] == retry["twin_id"] and closed["state"] == retry["state"]
                assert closed["state"]["kind"] == "published"
                receipt = closed["state"]["receipt"]
                stored = path / "dataset" / (receipt["case_id"] + ".json")
                assert sha(stored) == receipt["sha256"] and stored.stat().st_size == receipt["bytes"]
                assert receipt["case_id"] != twin and all(s.encode() not in stored.read_bytes() for s in [owner, twin])
                status = json.loads((await session.read_resource(AnyUrl(f"hemo://twins/{twin}/status"))).contents[0].text)
                assert status["state"]["receipt"] == receipt
                # An active second twin must be retained when the SDK closes stdin.
                active = (await call("create_twin_from_mesh", create_args()))["data"]
    files = case_files(path, 3)
    assert not (path / "stderr.log").read_text().strip()
    return {"protocol_version": initialized.protocolVersion, "sdk_version": importlib.metadata.version("mcp"),
            "calls": calls, "startup_failure": startup_failure["error"],
            "startup_failure_committed_no_result": True,
            "main_inflow": "Explicit nonperiodic ramp from zero to 0.5 L/min over 0.2 seconds; same calibrated CO as the rejected abrupt startup.",
            "baseline": baseline, "revised_run": run, "metrics": metrics,
            "receipt": receipt, "explicit_delete_retry_receipt_identical": True, "active_twin_at_disconnect": active["twin_id"],
            "case_files": files, "empty_outbox_after_disconnect": True, "tools_sha256": sha(path / "tools.json"),
            "geometry_sha256": sha(path / "geometry.glb.gz")}


def shutdown_probe(binary, path, mode):
    env = dict(os.environ, HEMO_OWNER_ID=str(uuid.uuid4()), HEMO_DATA_DIRECTORY=str(path))
    process = subprocess.Popen([str(binary)], stdin=subprocess.PIPE, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                               text=True, env=env)
    try:
        def send(value):
            process.stdin.write(json.dumps(value) + "\n")
            process.stdin.flush()

        def receive():
            with selectors.DefaultSelector() as selector:
                selector.register(process.stdout, selectors.EVENT_READ)
                assert selector.select(30), "stdio probe response timeout"
            return json.loads(process.stdout.readline())

        send({"jsonrpc": "2.0", "id": 1, "method": "initialize", "params": {"protocolVersion": "2025-06-18",
              "capabilities": {}, "clientInfo": {"name": "shutdown-probe", "version": "1"}}})
        assert receive()["result"]["protocolVersion"] == "2025-06-18"
        send({"jsonrpc": "2.0", "method": "notifications/initialized"})
        send({"jsonrpc": "2.0", "id": 2, "method": "tools/call", "params": {"name": "create_twin_from_mesh",
              "arguments": create_args()}})
        assert not receive()["result"]["isError"]
        start = time.monotonic()
        if mode == "eof":
            process.stdin.close()
        else:
            # Keep stdin open: verifies SIGTERM even with Tokio's pending stdin read.
            process.send_signal(signal.SIGTERM)
        code = process.wait(timeout=10)
        elapsed = time.monotonic() - start
        stderr = process.stderr.read()
        assert code == 0 and not stderr.strip(), (code, stderr)
        return {"mode": mode, "exit_code": code, "shutdown_wall_seconds": elapsed,
                "case_files": case_files(path, 1), "empty_outbox": True}
    finally:
        if process.poll() is None:
            process.kill()
            process.wait()
        for stream in [process.stdin, process.stdout, process.stderr]:
            stream.close()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("data/mcp-validation/workflow.json"))
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    binary = root / "target/release/hemo-mcp"
    assert binary.is_file(), "Build the release server first"
    sources = [root / "Cargo.toml", root / "Cargo.lock", Path(__file__).resolve(),
               root / "scripts/requirements-mcp-validation.txt", root / "scripts/validate_api_workflow.py",
               root / "docs/mcp-tools.json", root / "crates/hemo-mcp/tests/fixtures/stenosed-tube.stl"]
    for crate in (root / "crates").iterdir():
        sources.append(crate / "Cargo.toml")
        for folder in ["src", "tests", "examples"]:
            for extension in ["*.rs", "*.wgsl"]:
                sources.extend((crate / folder).rglob(extension))
    hashes = {str(p.relative_to(root)): sha(p) for p in sorted(sources)}
    binary_hash = sha(binary)
    run = root / "data/mcp-validation/runs" / str(uuid.uuid4())
    for name in ["sdk", "eof", "sigterm"]:
        (run / name).mkdir(parents=True)
    before = resource.getrusage(resource.RUSAGE_CHILDREN)
    start = time.monotonic()
    sdk = asyncio.run(sdk_run(binary, run / "sdk"))
    probes = [shutdown_probe(binary, run / mode, mode) for mode in ["eof", "sigterm"]]
    after = resource.getrusage(resource.RUSAGE_CHILDREN)
    assert sha(binary) == binary_hash and all(sha(root / name) == value for name, value in hashes.items())
    record = {"schema": "hemo-mcp-workflow-v1", "recorded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
              "data_kind": "synthetic", "external_publication": False, "local_run_directory": str(run.relative_to(root)),
              "sdk": sdk, "shutdown_probes": probes, "source_sha256": hashes, "binary_sha256": binary_hash,
              "python_packages": {d.metadata["Name"]: d.version for d in importlib.metadata.distributions()},
              "process": {"wall_seconds": time.monotonic() - start, "user_cpu_seconds": after.ru_utime - before.ru_utime,
                          "system_cpu_seconds": after.ru_stime - before.ru_stime, "peak_rss_bytes": after.ru_maxrss * 1024},
              "host": {"os": platform.system(), "architecture": platform.machine()},
              "limitations": ["Synthetic local stdio/storage only, not hosted publication or patient-based validation.",
                              "MCP 2025-06-18 over stdio; Streamable HTTP transport is not implemented.",
                              "1D/RCR only. Anatomical labels, hyperemic FFR, trained 3D fields and bypass remain unavailable.",
                              "Protocol and scientific workers are bounded, but blocking storage has no hard shutdown deadline.",
                              "Recovery retains the last durable de-identified checkpoint; later unacknowledged changes can be absent, and raw sessions are not restored. Complete memory erasure is not guaranteed."]}
    # Keep generated evidence paths portable within the workspace.
    for section in [record["sdk"], *record["shutdown_probes"]]:
        for file in section["case_files"]:
            file["path"] = str(Path(file["path"]).relative_to(root))
    output = args.output if args.output.is_absolute() else root / args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps({"output": str(output), "sdk_calls": len(sdk["calls"]), "sdk_version": sdk["sdk_version"],
                      "receipt": sdk["receipt"], "shutdown_exit_codes": [p["exit_code"] for p in probes]}, indent=2))


if __name__ == "__main__":
    main()
