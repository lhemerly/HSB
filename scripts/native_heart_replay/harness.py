#!/usr/bin/env python3
"""Run one isolated idealized heart integration through MCP stdio."""
import argparse
import hashlib
import json
import math
import os
from pathlib import Path
import select
import subprocess
import sys
import time
import uuid

from verify_frame import tetra_quality, verify

ROOT = Path(__file__).resolve().parent
FIBERS = dict(alpha_endo_deg=60.0, alpha_epi_deg=-60.0, beta_endo_deg=0.0, beta_epi_deg=0.0)
MECHANICS = dict(
    constitutive_model="neo_hookean_st91", young_modulus_pa=80000.0, poisson_ratio=0.4,
    lv_pressure_pa=100.0,
    dynamics=dict(density_kg_m3=1050.0, time_step_seconds=0.001, number_of_steps=4,
                  output_interval_steps=2, pressure_ramp_seconds=0.002),
    active_fiber_stress=dict(peak_second_piola_stress_pa=200.0, ramp_seconds=0.004),
)


def check(value, message):
    if not value:
        raise RuntimeError(message)


def sha(path):
    with open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def save(path, data):
    path.write_text(json.dumps(data, indent=2, allow_nan=False) + "\n")


class Client:
    def __init__(self, child, log):
        self.child = child
        self.log = log
        self.seq = 0

    def log_message(self, direction, payload):
        self.log.write(json.dumps(dict(direction=direction, payload=payload)) + "\n")
        self.log.flush()

    def send(self, data):
        data["jsonrpc"] = "2.0"
        self.log_message("request", data)
        self.child.stdin.write((json.dumps(data) + "\n").encode())
        self.child.stdin.flush()

    def rpc(self, method, params):
        self.seq += 1
        self.send(dict(id=self.seq, method=method, params=params))
        check(select.select([self.child.stdout], [], [], 720)[0], "stdio response timed out")
        line = self.child.stdout.readline()
        check(line, "unexpected stdio EOF")
        result = json.loads(line)
        self.log_message("response", result)
        check(result.get("id") == self.seq and "result" in result, str(result))
        return result["result"]

    def tool(self, name, **kwargs):
        print(name, flush=True)
        result = self.rpc("tools/call", dict(name=name, arguments=kwargs))
        check(not result.get("isError"), f"{name}: {result}")
        return result["structuredContent"]["data"]


def run(args, out, receipt):
    native = {name: os.environ[name] for name in ("HEMO_TETGEN_BIN", "HEMO_SVMULTIPHYSICS_BIN")}
    for name in ("HEMO_SVMP_RUNTIME_PREFIX", "HEMO_SVMP_LIBRARY_DIRS"):
        if name in os.environ:
            native[name] = os.environ[name]
    bundle = args.correction_bundle.resolve(strict=True)
    revision = bundle / "revision"
    fixture = (revision / "corrected.glb").resolve(strict=True)
    server = args.server.resolve(strict=True)
    receipt["inputs"] = {key: dict(path=str(path), sha256=sha(path)) for key, path in [
        ("fixture", fixture), ("server", server), ("tetgen", native["HEMO_TETGEN_BIN"]),
        ("svmultiphysics", native["HEMO_SVMULTIPHYSICS_BIN"])]}
    for key in ("tetgen", "svmultiphysics"):
        with open(receipt["inputs"][key]["path"], "rb") as f:
            check(f.read(4) == b"\x7fELF", f"{key} must be a native ELF executable")
    receipt["environment"] = native
    env = dict(PATH="/usr/bin:/bin", LC_ALL="C", HOME=str(out), HEMO_OWNER_ID=str(uuid.uuid4()),
               HEMO_DATA_DIRECTORY=str(out/"store"), **native)
    with (out/"stdio.jsonl").open("w") as log, (out/"stderr.log").open("wb") as err:
        child = subprocess.Popen([server, "--stdio"], stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                                 stderr=err, env=env, cwd=out)
        try:
            c = Client(child, log)
            init = c.rpc("initialize", dict(protocolVersion="2025-06-18", capabilities={},
                         clientInfo=dict(name="heart-native-integration", version="1")))
            check(init["protocolVersion"] == "2025-06-18", "MCP version")
            c.send(dict(method="notifications/initialized"))
            names = {tool["name"] for tool in c.rpc("tools/list", {})["tools"]}
            check({"import_heart_model", "check_meshing_readiness", "mesh_heart_volume",
                   "generate_cardiac_fibers", "run_mechanics_simulation",
                   "export_simulation_frame_glb"} <= names, "missing MCP tools")
            model = c.tool("import_heart_model", path=str(fixture))
            check(model["status"] == "valid" and model["persisted"], "invalid fixture")
            mid = model["model_id"]
            ready = c.tool("check_meshing_readiness", model_id=mid)
            check(ready["ready"], "fixture failed mesh readiness")
            mesh = receipt["mesh"] = c.tool("mesh_heart_volume", model_id=mid)
            check(mesh["tetgen_sha256"].removeprefix("sha256:") == receipt["inputs"]["tetgen"]["sha256"],
                  "mesher identity mismatch")
            vid = mesh["volume_id"]
            volume_dir = out/"store"/"volumes"/vid.removeprefix("sha256:")
            meshing = json.loads((volume_dir/"meshing.json").read_text())
            receipt["element_quality"] = tetra_quality(volume_dir, meshing["quality_targets"])
            check(receipt["element_quality"]["tetrahedra"] == mesh["cell_count"], "element count mismatch")
            evidence = dict(volume_id=vid, correction_dir=str(revision), handoff=str(bundle/"handoff/handoff.json"),
                            review=str(bundle/"review.json"), source=str(bundle/"original.glb"),
                            source_provenance=str(bundle/"source.json"), edited_blend=str(bundle/"edited.blend"))
            # A changed evidence file must fail before the mechanics call.
            mismatch = c.rpc("tools/call", dict(name="check_corrected_simulation_readiness",
                            arguments={**evidence, "source": str(fixture)}))
            check(mismatch.get("isError") and mismatch["structuredContent"]["error"]["code"] ==
                  "correction_provenance_mismatch", "mismatched correction provenance was accepted")
            readiness = receipt["readiness"] = c.tool("check_corrected_simulation_readiness", **evidence)
            check(readiness["status"] == "simulation_ready" and readiness["model_id"] == mid,
                  "Blender correction or volume provenance failed")
            fibers = receipt["fibers"] = c.tool("generate_cardiac_fibers", volume_id=vid, **FIBERS)
            check(fibers["cell_count"] == mesh["cell_count"] > 0 and
                  fibers["max_unit_norm_error"] <= 1e-12, "fiber count/norm")
            sim = receipt["simulation"] = c.tool("run_mechanics_simulation", volume_id=vid, **MECHANICS)
            frames = sim["frames"]
            check([f["step"] for f in frames] == [2, 4], "frame cadence")
            check(sim["research_only"] and not sim["clinical_validation"], "mechanics scope")
            for frame in frames:
                file, = (out/"store"/"simulations").rglob(Path(frame["vtu_rel_path"]).name)
                check(sha(file) == frame["sha256"].removeprefix("sha256:"), "native frame digest")
                check(math.isfinite(frame["maximum_displacement_m"]) and
                      frame["maximum_displacement_m"] > 0, "expected measurable motion")
            path = out / "deformed.glb"
            export = receipt["export"] = c.tool("export_simulation_frame_glb",
                simulation_id=sim["simulation_id"], step=4, path=str(path))
            check(export["sha256"].removeprefix("sha256:") == sha(path), "deformed GLB digest")
            check(export["step"] == 4 and math.isclose(export["time_seconds"], 0.004)
                  and math.isclose(export["maximum_displacement_m"],frames[-1]["maximum_displacement_m"]),
                  "export frame disagreement")
            sim_dir = out/"store"/"simulations"/sim["simulation_id"].removeprefix("sha256:")
            execution = json.loads((sim_dir/"execution.json").read_text())
            check(execution["exit_code"] == 0 and execution["nonlinear_stopping"]["converged_steps"] == 4
                  and execution["solver_sha256"] == receipt["inputs"]["svmultiphysics"]["sha256"]
                  and execution["fiber_binding"]["source_mesh_sha256"] == fibers["fibers_sha256"].removeprefix("sha256:"),
                  "native execution, convergence or fiber provenance mismatch")
            audit = receipt["frame_audit"] = verify(sim_dir, volume_dir, sim_dir/frames[-1]["vtu_rel_path"], path)
            check(math.isclose(audit["maximum_displacement_m"], export["maximum_displacement_m"]),
                  "native displacement magnitude mismatch")
            reimport = c.tool("import_heart_model", path=str(path))
            check(reimport["status"] == "valid" and reimport["model_id"] != mid, "deformed model admission")
            receipt["deformed_model_id"] = reimport["model_id"]
        finally:
            child.stdin.close()
            try:
                receipt["server_exit"] = child.wait(timeout=8)
            except subprocess.TimeoutExpired:
                child.kill()
                receipt["server_exit"] = child.wait()
    check(receipt["server_exit"] == 0, "server shutdown")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("correction_bundle", type=Path, help="Output directory from check_synthetic_lv.sh")
    parser.add_argument("--server", type=Path, required=True)
    parser.add_argument("--out", type=Path, default=ROOT/"runs"/time.strftime("%Y%m%d-%H%M%S"))
    args = parser.parse_args()
    os.umask(0o077)
    out = args.out.resolve()
    out.mkdir(parents=True, exist_ok=False)
    receipt = dict(status="failed", research_only=True, clinical_validation=False,
                   mechanics_parameters=MECHANICS, fiber_parameters=FIBERS)
    start = time.monotonic()
    try:
        run(args, out, receipt)
        receipt["status"] = "completed_unvalidated"
    except Exception as exc:
        receipt["error"] = str(exc)
        print(str(exc), file=sys.stderr)
    finally:
        receipt["wall_seconds"] = time.monotonic() - start
        save(out/"receipt.json", receipt)
    sys.exit(int(receipt["status"] == "failed"))
