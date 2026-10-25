#!/usr/bin/env python3
"""Kill and restart the actual REST/MCP hosts after verified scientific checkpoints.

Build release hemo-api/hemo-mcp first. Run with the isolated MCP validation venv.
Synthetic fixtures only; no external publication or power-loss claim.
"""
import argparse
import datetime
import hashlib
import http.client
import json
import os
from pathlib import Path
import re
import selectors
import signal
import subprocess
import time
import uuid
from jsonschema import Draft202012Validator
from validate_api_workflow import synthetic_stl
from validate_mcp_workflow import create_args


def digest(data):
    return hashlib.sha256(data).hexdigest()


class Host:
    def __init__(self, binary, directory, mode, owner, token, label):
        self.mode, self.token = mode, token
        self.log = directory / (label + ".stderr.log")
        self.stderr = self.log.open("w")
        env = dict(os.environ, HEMO_DATA_DIRECTORY=str(directory), HEMO_OWNER_ID=owner,
                   HEMO_API_TOKEN=token, HEMO_BIND_ADDRESS="127.0.0.1:0")
        self.process = subprocess.Popen([str(binary)], env=env, stdin=subprocess.PIPE,
                                        stdout=subprocess.PIPE, stderr=self.stderr, text=True)
        self.next_id = 0

    def start(self):
        if self.mode == "rest":
            until = time.monotonic() + 30
            while time.monotonic() < until:
                match = re.search(r"listening on 127\.0\.0\.1:(\d+)", self.log.read_text())
                if match:
                    self.port = int(match[1])
                    return
                assert self.process.poll() is None, "REST host exited before listening"
                time.sleep(0.005)
            raise AssertionError("REST startup timeout")
        result = self.rpc("initialize", {"protocolVersion": "2025-06-18", "capabilities": {},
                                         "clientInfo": {"name": "crash-regression", "version": "1"}})
        assert result["result"]["protocolVersion"] == "2025-06-18"
        self.send({"jsonrpc": "2.0", "method": "notifications/initialized"})

    def send(self, value):
        self.process.stdin.write(json.dumps(value) + "\n")
        self.process.stdin.flush()

    def receive(self):
        with selectors.DefaultSelector() as selector:
            selector.register(self.process.stdout, selectors.EVENT_READ)
            assert selector.select(30), "MCP reply timeout"
        line = self.process.stdout.readline()
        assert line, "MCP host closed stdout"
        return json.loads(line)

    def rpc(self, method, params):
        self.next_id += 1
        self.send({"jsonrpc": "2.0", "id": self.next_id, "method": method, "params": params})
        reply = self.receive()
        assert reply["id"] == self.next_id, reply
        return reply

    def tool(self, name, arguments):
        if hasattr(self, "tool_schemas"):
            Draft202012Validator(self.tool_schemas[name]["inputSchema"]).validate(arguments)
        reply = self.rpc("tools/call", {"name": name, "arguments": arguments})
        assert "error" not in reply and not reply["result"]["isError"], reply
        if hasattr(self, "tool_schemas"):
            Draft202012Validator(self.tool_schemas[name]["outputSchema"]).validate(reply["result"]["structuredContent"])
        return reply["result"]["structuredContent"]["data"]

    def resource(self, uri):
        reply = self.rpc("resources/read", {"uri": uri})
        assert "error" not in reply, reply
        return json.loads(reply["result"]["contents"][0]["text"])

    def http(self, method, path, body=None, headers=None, expected=200, raw=False):
        headers = dict(headers or {}, Authorization="Bearer " + self.token)
        if isinstance(body, dict):
            body = json.dumps(body).encode()
            headers["Content-Type"] = "application/json"
        connection = http.client.HTTPConnection("127.0.0.1", self.port, timeout=30)
        try:
            connection.request(method, path, body=body, headers=headers)
            response = connection.getresponse()
            data = response.read()
            assert response.status == expected, (response.status, data[:1000])
            return data if raw else json.loads(data)
        finally:
            connection.close()

    def terminate(self, kill=False):
        if self.process.poll() is None:
            if kill:
                self.process.kill()
            elif self.mode == "rest":
                self.process.send_signal(signal.SIGTERM)
            else:
                self.process.stdin.close()
        code = self.process.wait(timeout=15)
        for stream in [self.process.stdin, self.process.stdout]:
            if not stream.closed:
                stream.close()
        self.stderr.close()
        return code


def checkpoint(directory, status, forbidden):
    retention = status["checkpoint"]
    assert not retention["pending"] and retention["last_durable"] is not None
    receipt = retention["last_durable"]
    assert retention["case_id"] == receipt["case"]["case_id"]
    path = directory / "checkpoints" / (retention["case_id"] + ".json")
    contents = path.read_bytes()
    value = json.loads(contents)
    assert set(value) == {"checkpoint_version", "sequence", "case"} and value["checkpoint_version"] == 1
    assert value["sequence"] == receipt["sequence"]
    # Extract the original nested JSON bytes independently of Python's float
    # formatting, then verify the canonical case receipt supplied by the host.
    text = contents.decode()
    offset = re.search(r'"case"\s*:\s*', text).end()
    parsed, end = json.JSONDecoder().raw_decode(text, offset)
    case_bytes = text[offset:end].encode()
    assert parsed == value["case"] and digest(case_bytes) == receipt["case"]["sha256"]
    assert len(case_bytes) == receipt["case"]["bytes"]
    assert all(str(v).encode() not in contents for v in forbidden)
    assert not list((directory / "dataset").glob("*.json"))
    assert not list((directory / "outbox").iterdir())
    return receipt, contents, case_bytes


def run_mode(root, run, mode, closed_circulation=False):
    directory = run / mode
    directory.mkdir()
    binary = root / "target/release" / ("hemo-api" if mode == "rest" else "hemo-mcp")
    owner, token = str(uuid.uuid4()), uuid.uuid4().hex + uuid.uuid4().hex
    hosts = []
    def launch(label):
        host = Host(binary, directory, mode, owner, token, label)
        hosts.append(host)
        return host
    try:
        host = launch("initial")
        host.start()
        arguments = create_args()
        circuit = None
        solver = "coupled0d1d" if closed_circulation else "wave1d"
        if closed_circulation:
            circuit = json.loads((root / "crates/hemo-service/tests/fixtures/closed-circuit.json").read_text())
            arguments["inflow"] = {"kind": "closed_circulation", "circuit": circuit}
            arguments["heart_rate_bpm"] = 75
            for field in ["inflow_csv", "venous_pressure_mmhg", "proximal_resistance_fraction"]:
                arguments.pop(field)
        if mode == "mcp":
            host.tool_schemas = {tool["name"]: tool for tool in host.rpc("tools/list", {})["result"]["tools"]}
        frame_diagnostics = None
        if mode == "rest":
            options = {key: arguments[key] for key in ["mesh_format", "geometry_units", "data_origin", "inlet_boundary", "wall", "inflow", "venous_pressure_mmhg", "proximal_resistance_fraction"] if key in arguments}
            clinical = {key: arguments[key] for key in ["systolic_bp_mmhg", "diastolic_bp_mmhg", "heart_rate_bpm", "cardiac_output_l_min", "cardiac_output_origin"]}
            fields = [("options", json.dumps(options).encode()), ("clinical", json.dumps(clinical).encode()),
                      ("mesh", synthetic_stl())]
            if "inflow_csv" in arguments:
                fields.append(("inflow", arguments["inflow_csv"].encode()))
            body = b"".join(b'--checkpoint-boundary\r\nContent-Disposition: form-data; name="' + name.encode()
                            + b'"\r\n\r\n' + value + b'\r\n' for name, value in fields) + b'--checkpoint-boundary--\r\n'
            created = host.http("POST", "/v1/twins", body, {"Content-Type": "multipart/form-data; boundary=checkpoint-boundary",
                                "X-Hemo-Data-Policy-Ack": "individual-cases-v1"}, expected=201)
            twin = created["twin_id"]
            prefix = "/v1/twins/" + twin
            initial = host.http("GET", prefix)
            host.http("POST", prefix + "/intervene", {"interventions": [{"kind": "occlude", "branch_id": 0,
                      "restriction": {"kind": "resistance_multiplier", "multiplier": 2.0}}]})
            simulation = host.http("POST", prefix + "/simulate", {"solver": solver, "duration_seconds": 0.8 if closed_circulation else 0.2,
                                   "sample_interval_seconds": 0.01 if closed_circulation else 0.002})
            status = host.http("GET", prefix)
            schema = host.http("GET", "/v1/dataset/schema")
            run_id = simulation["run_id"]
            assert simulation["solver"] == solver
            if closed_circulation:
                result = host.http("GET", prefix + "/result?limit=256")
                assert result["next_offset"] is None
                frames = result["frames"]
                initial_volume = frames[0]["circuit"]["total_circulation_volume_m3"]
                errors = []
                for frame in frames:
                    c = frame["circuit"]
                    assert len(c["pressures_pa"]) == len(c["volumes_m3"]) == 2
                    assert all(v > 0 for v in c["volumes_m3"])
                    independently_summed = sum(c["volumes_m3"]) + sum(b["lumen_volume_m3"] for b in frame["branches"])
                    assert abs(independently_summed - c["total_circulation_volume_m3"]) < 1e-16
                    errors.append(abs(independently_summed - initial_volume))
                assert max(errors) < 1e-15
                inlet_flows = [f["branches"][0]["inlet_flow_m3_s"] for f in frames]
                assert max(inlet_flows) - min(inlet_flows) > 1e-9
                assert abs(simulation["total_circulation_volume_change_m3"]) < 1e-15
                frame_diagnostics = {"frame_count": len(frames), "maximum_total_volume_error_m3": max(errors),
                                     "inlet_flow_range_m3_s": [min(inlet_flows), max(inlet_flows)], "frames": frames}
        else:
            if "inflow_csv" in arguments:
                arguments["inflow_csv"] = arguments["inflow_csv"].replace("\n3,", "\n1000,")
            created = host.tool("create_twin_from_mesh", arguments)
            twin = created["twin_id"]
            initial = host.resource(f"hemo://twins/{twin}/status")
            host.tool("apply_intervention", {"twin_id": twin, "intervention_type": "stent", "parameters": {
                      "centerline_branch_id": 0, "start_s": 0.3, "end_s": 0.7, "target_radius_mm": 1.8, "blend_mm": 0}})
            simulation = host.tool("run_simulation", {"twin_id": twin, "compute_3d_fields": False,
                                   "cardiac_cycles": 1, "sample_interval_seconds": 0.02})
            status = host.resource(f"hemo://twins/{twin}/status")
            schema = host.resource("hemo://dataset/schema")
            run_id = simulation["run"]["run_id"]
            assert simulation["run"]["solver"] == solver
            if closed_circulation:
                assert simulation["cycle_period_seconds"] == 0.8
                assert abs(simulation["run"]["total_circulation_volume_change_m3"]) < 1e-15
        assert initial["checkpoint"]["last_durable"]["sequence"] == 0
        assert status["twin"]["latest_run_id"] == run_id
        receipt, snapshot, case_bytes = checkpoint(directory, status, [owner, token, twin, run_id, created["revision_id"]])
        assert receipt["sequence"] == 2 and len(json.loads(case_bytes)["simulations"]) == 1
        retained = json.loads(case_bytes)
        assert retained["simulations"][0]["solver"] == solver
        assert "maximum_elastance" not in case_bytes.decode()
        Draft202012Validator(schema).validate(retained)
        competing = launch("competing")
        assert competing.process.wait(timeout=10) == 1
        assert not competing.process.stdout.read()
        competing.terminate()
        assert (directory / "checkpoints" / (receipt["case"]["case_id"] + ".json")).read_bytes() == snapshot
        interrupted_run = False
        if mode == "mcp":
            host.next_id += 1
            host.send({"jsonrpc": "2.0", "id": host.next_id, "method": "tools/call", "params": {
                "name": "run_simulation", "arguments": {"twin_id": twin, "compute_3d_fields": False,
                "cardiac_cycles": 100, "sample_interval_seconds": 0.02}}})
            deadline = time.monotonic() + 2
            while True:
                active = host.resource(f"hemo://twins/{twin}/status")
                if active["twin"]["simulation_in_progress"]:
                    break
                assert time.monotonic() < deadline, "simulation reservation was not observed"
                time.sleep(0.001)
            assert active["twin"]["latest_run_id"] == run_id
            interrupted_run = True
        killed = host.terminate(kill=True)
        assert killed == -signal.SIGKILL
        assert not list((directory / "dataset").glob("*.json")), "kill must precede finalization"
        assert (directory / "checkpoints" / (receipt["case"]["case_id"] + ".json")).read_bytes() == snapshot
        # A malformed retained checkpoint must stop startup before admission,
        # remain available for repair, and never reach the public dataset.
        checkpoint_path = directory / "checkpoints" / (receipt["case"]["case_id"] + ".json")
        corrupted = json.loads(snapshot)
        corrupted["patient_name"] = "SYNTHETIC-FORBIDDEN-FIELD"
        bad_bytes = json.dumps(corrupted).encode()
        checkpoint_path.write_bytes(bad_bytes)
        rejected = launch("invalid-checkpoint")
        assert rejected.process.wait(timeout=10) == 1
        assert not rejected.process.stdout.read()
        rejected.terminate()
        assert checkpoint_path.read_bytes() == bad_bytes
        assert not list((directory / "dataset").glob("*.json"))
        assert "SYNTHETIC-FORBIDDEN-FIELD" not in rejected.log.read_text()
        checkpoint_path.write_bytes(snapshot)
        restarts = []
        for number in range(2):
            restarted = launch(f"restart-{number}")
            restarted.start()
            stored = directory / "dataset" / (receipt["case"]["case_id"] + ".json")
            assert stored.read_bytes() == case_bytes
            assert len(list((directory / "dataset").glob("*.json"))) == 1
            assert not list((directory / "checkpoints").glob("*.json")) and not list((directory / "outbox").iterdir())
            if mode == "rest":
                assert restarted.http("GET", "/v1/dataset/cases")["cases"] == [receipt["case"]["case_id"]]
                assert restarted.http("GET", "/v1/dataset/cases/" + receipt["case"]["case_id"], raw=True) == case_bytes
                restarted.http("GET", prefix, expected=404)
            else:
                assert restarted.rpc("resources/read", {"uri": f"hemo://twins/{twin}/status"})["error"]["code"] == -32002
            code = restarted.terminate()
            assert code == 0
            restarts.append({"exit_code": code, "case_sha256": digest(stored.read_bytes()), "case_count": 1})
        return {"mode": mode, "model_kind": solver, "input_circuit": circuit, "frame_diagnostics": frame_diagnostics, "checkpoint_receipt": receipt, "checkpoint_sha256": digest(snapshot),
                "initial_checkpoint_sequence": 0, "final_checkpoint_sequence": 2,
                "original_process_exit_code": killed, "competing_host_exit_code": 1,
                "invalid_checkpoint_host_exit_code": 1, "invalid_checkpoint_preserved": True,
                "interrupted_uncommitted_simulation": interrupted_run, "restarts": restarts,
                "no_raw_session_restoration": True, "checkpoint_and_outbox_cleared": True,
                "case": json.loads(case_bytes), "case_path": str(stored.relative_to(root))}
    finally:
        for host in hosts:
            if host.process.poll() is None:
                host.terminate(kill=True)
            elif not host.stderr.closed:
                host.terminate()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, default=Path("data/checkpoint-validation/workflow.json"))
    parser.add_argument("--closed-circulation", action="store_true", help="Use explicit synthetic cardiac circuit in both adapters")
    args = parser.parse_args()
    root = Path(__file__).resolve().parents[1]
    sources = [root / "Cargo.toml", root / "Cargo.lock", Path(__file__).resolve(),
               root / "scripts/validate_api_workflow.py", root / "scripts/validate_mcp_workflow.py",
               root / "scripts/requirements-mcp-validation.txt"]
    for crate in (root / "crates").iterdir():
        sources.append(crate / "Cargo.toml")
        for folder in ["src", "tests", "examples"]:
            sources.extend((crate / folder).rglob("*.rs"))
            sources.extend((crate / folder).rglob("*.wgsl"))
            sources.extend((crate / folder).rglob("*.json"))
            sources.extend((crate / folder).rglob("*.stl"))
    hashes = {str(p.relative_to(root)): digest(p.read_bytes()) for p in sorted(sources)}
    binaries = {name: digest((root / "target/release" / name).read_bytes()) for name in ["hemo-api", "hemo-mcp"]}
    run = root / "data/checkpoint-validation/runs" / str(uuid.uuid4())
    run.mkdir(parents=True)
    start = time.monotonic()
    outcomes = [run_mode(root, run, mode, args.closed_circulation) for mode in ["rest", "mcp"]]
    assert all(digest((root / p).read_bytes()) == h for p, h in hashes.items())
    assert all(digest((root / "target/release" / n).read_bytes()) == h for n, h in binaries.items())
    record = {"schema": "hemo-checkpoint-crash-workflow-v1", "recorded_utc": datetime.datetime.now(datetime.timezone.utc).isoformat(),
              "data_kind": "synthetic", "closed_circulation": args.closed_circulation, "external_publication": False, "outcomes": outcomes,
              "source_sha256": hashes, "binary_sha256": binaries, "wall_seconds": time.monotonic() - start,
              "local_run_directory": str(run.relative_to(root)),
              "log_sha256": {str(p.relative_to(root)): digest(p.read_bytes()) for p in run.rglob("*.log")},
              "limitations": ["Actual SIGKILL/restart on one local filesystem, not a power-loss or storage-controller test.",
                              "Recovery publishes the last durable de-identified snapshot; raw sessions/workers are not restored.",
                              "Unacknowledged changes after the last durable checkpoint may be absent.",
                              "Synthetic local cases only; no external hosting or clinical validation."]}
    output = args.output if args.output.is_absolute() else root / args.output
    output.parent.mkdir(parents=True, exist_ok=True)
    output.write_text(json.dumps(record, indent=2) + "\n")
    print(json.dumps({"output": str(output), "modes": [x["mode"] for x in outcomes],
                      "case_ids": [x["checkpoint_receipt"]["case"]["case_id"] for x in outcomes]}, indent=2))


if __name__ == "__main__":
    main()
