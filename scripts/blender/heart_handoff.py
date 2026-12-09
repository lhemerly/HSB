"""Run in Blender with --background --factory-startup --disable-autoexec --python-exit-code 1."""
import argparse
from collections import Counter
import hashlib
import json
import select
from pathlib import Path
import struct
import subprocess
import sys

import bpy
from mathutils import Vector

REQUIRED = {"epi", "lv_endo", "base"}
BOUNDARIES = REQUIRED | {"rv_endo", "scar", "aorta", "la", "ra", "mitral_ring", "aortic_ring"}
MAX_ASSET_BYTES = 256 * 1024 * 1024


def require(condition, message):
    if not condition:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def write_json(path, value):
    with path.open("x") as stream:
        json.dump(value, stream, indent=2, allow_nan=False)
        stream.write("\n")


def load_receipt(path):
    require(0 < path.stat().st_size <= 4 * 1024 * 1024, "Unexpected receipt size")
    with path.open() as stream:
        value = json.load(stream)
    require(isinstance(value, dict) and value, "Expected a nonempty receipt object")
    return value


def load_source(path):
    size = path.stat().st_size
    require(20 <= size <= MAX_ASSET_BYTES, "GLB exceeds handoff size limit")
    with path.open("rb") as stream:
        magic, version, length, nbytes, kind = struct.unpack("<4sIII4s", stream.read(20))
        require((magic, version, length, kind) == (b"glTF", 2, size, b"JSON"), "Invalid GLB header")
        require(nbytes <= min(size - 20, 8 * 1024 * 1024), "Invalid GLB JSON size")
        doc = json.loads(stream.read(nbytes))
    for item in doc.get("buffers", []) + doc.get("images", []):
        require("uri" not in item, "Input must be a self-contained GLB")


def prepare(args):
    load_source(args.source)
    receipt = load_receipt(args.provenance)
    # Accept either the tools/call result or its structuredContent.data object.
    data = receipt.get("result", receipt)
    data = data.get("structuredContent", data)
    data = data.get("data", data)
    data = data.get("details", data)
    binding = data.get("preview_sha256") or data.get("original_glb_sha256")
    require(isinstance(binding, str) and binding.removeprefix("sha256:") == digest(args.source),
            "Source receipt must identify this exact preview GLB by SHA-256")
    args.out.mkdir(parents=True, exist_ok=False)
    bpy.ops.wm.read_factory_settings(use_empty=True)
    scene = bpy.context.scene
    scene.unit_settings.system = "METRIC"
    scene.unit_settings.scale_length = 1.0
    bpy.ops.import_scene.gltf(filepath=str(args.source), merge_vertices=True)
    meshes = [ob for ob in scene.objects if ob.type == "MESH"]
    require(meshes, "GLB has no mesh")
    corners = [ob.matrix_world @ Vector(p) for ob in meshes for p in ob.bound_box]
    low, high = (Vector([f(p[i] for p in corners) for i in range(3)]) for f in (min, max))
    span = max(high-low)
    require(span > 0, "Zero-size preview")
    for screen in bpy.data.screens:
        for area in screen.areas:
            if area.type == "VIEW_3D":
                space = area.spaces.active
                space.region_3d.view_location = (high + low) * .5
                space.region_3d.view_distance = span * 2
                space.clip_start = max(span * .0001, .000001)
                space.shading.color_type = "MATERIAL"
    scene["heart_source_sha256"] = digest(args.source)
    scene["heart_provenance_sha256"] = digest(args.provenance)
    scene["heart_source_frame"] = "glTF Y-up metres imported into Blender Z-up metres"
    scene["heart_research_only"] = True
    blend = args.out / "editable.blend"
    bpy.ops.wm.save_as_mainfile(filepath=str(blend))
    write_json(args.out / "handoff.json", {
        "schema": "heart-blender-handoff-v1", "status": "preview_ready",
        "source_sha256": scene["heart_source_sha256"], "source_provenance_sha256": scene["heart_provenance_sha256"],
        "initial_blend_sha256": digest(blend), "source": str(args.source.resolve()),
        "source_frame": scene["heart_source_frame"], "parts": [ob.name for ob in meshes],
        "clinical_validation": False})


def native_import(binary, mesh):
    requests = [
        {"id": 1, "method": "initialize", "params": {"protocolVersion": "2025-06-18", "capabilities": {},
          "clientInfo": {"name": "HEART Blender handoff", "version": "1"}}},
        {"method": "notifications/initialized"},
        {"id": 2, "method": "tools/list", "params": {}},
        {"id": 3, "method": "tools/call", "params": {"name": "import_heart_model",
          "arguments": {"path": str(mesh.resolve()), "format": "glb"}}}]
    replies = {}
    with subprocess.Popen([str(binary.resolve()), "--stdio"], text=True,
                          stdin=subprocess.PIPE, stdout=subprocess.PIPE) as proc:
        try:
            for req in requests:
                proc.stdin.write(json.dumps({"jsonrpc": "2.0", **req}) + "\n")
                proc.stdin.flush()
                if "id" in req:
                    require(select.select([proc.stdout], [], [], 300)[0], "MCP validation timed out")
                    msg = json.loads(proc.stdout.readline())
                    require(msg.get("id") == req["id"] and "result" in msg, f"MCP error: {msg}")
                    replies[req["id"]] = msg
                    if req["id"] == 2:
                        require(any(t["name"] == "import_heart_model" for t in msg["result"]["tools"]),
                                "Local MCP server lacks import_heart_model")
            proc.stdin.close()
            require(proc.wait(timeout=15) == 0, "MCP server exited unsuccessfully")
        finally:
            if proc.poll() is None:
                proc.kill()
    result = replies[3]["result"]["structuredContent"]
    require(isinstance(result.get("data"), dict), f"Native import failed: {result}")
    return result["data"]


def reimport(args):
    handoff = load_receipt(args.handoff)
    review = load_receipt(args.review)
    require(handoff.get("schema") == "heart-blender-handoff-v1", "Unknown handoff")
    require(review.get("schema") == "heart-blender-review-v1", "Unknown review schema")
    source_hash = digest(args.source)
    blend_hash = digest(args.blend)
    provenance_hash = digest(args.provenance)
    require(source_hash == handoff["source_sha256"] == review["source_sha256"], "Source digest mismatch")
    require(provenance_hash == handoff["source_provenance_sha256"] == review["source_provenance_sha256"],
            "Source provenance digest mismatch")
    require(blend_hash == review["edited_blend_sha256"], "Review does not describe this .blend")
    require(all(isinstance(review.get(k), str) and review[k].strip()
                for k in ["reviewer", "correction", "semantic_basis"]), "Incomplete correction review")
    args.out.mkdir(parents=True, exist_ok=False)
    bpy.ops.wm.open_mainfile(filepath=str(args.blend.resolve()), load_ui=False, use_scripts=False)
    scene = bpy.context.scene
    require(scene.get("heart_source_sha256") == source_hash and
            scene.get("heart_provenance_sha256") == provenance_hash, "Scene source lineage mismatch")
    require(scene.unit_settings.system == "METRIC" and scene.unit_settings.scale_length == 1,
            "Use metric scene units at scale 1")
    require(all(ob.type == "MESH" for ob in scene.objects), "Handoff scene must contain only surface meshes")
    meshes = list(scene.objects)
    require(meshes, "No corrected surfaces")
    counts = Counter()
    for ob in meshes:
        require(not ob.modifiers and not ob.hide_get() and not ob.hide_viewport,
                "Apply geometry modifiers and show all reviewed mesh objects before export")
        require(ob.matrix_world.to_3x3().determinant() > 0, "Apply mirrored transforms and check face winding")
        for poly in ob.data.polygons:
            require(len(poly.vertices) == 3, "Triangulate surfaces before review")
            mat = ob.data.materials[poly.material_index] if poly.material_index < len(ob.data.materials) else None
            counts[mat.name if mat else "(unassigned)"] += 1
    require(REQUIRED <= counts.keys(), "Review must explicitly assign epi, lv_endo and base materials")
    require(set(counts) <= BOUNDARIES, "Unreviewed or unsupported boundary material")
    require(dict(counts) == review["boundary_face_counts"], "Boundary face counts differ from review")
    corrected = args.out / "corrected.glb"
    bpy.ops.export_scene.gltf(filepath=str(corrected), export_format="GLB", export_yup=True,
                              export_normals=False, export_texcoords=False, export_animations=False,
                              export_image_format="NONE", export_materials="EXPORT")
    data = native_import(args.mcp, corrected)
    valid = data.get("status") == "valid" and data.get("persisted") is True
    if valid:
        native_counts = {item["tag"]: item["triangles"] for item in data["tags"]["regions"] if item["triangles"]}
        require(native_counts == dict(counts) and data["tags"]["untagged_faces"] == 0,
                "Native reimport did not preserve the reviewed face assignments")
    write_json(args.out / "validation.json", data)
    write_json(args.out / "correction.json", {
        "schema": "heart-blender-correction-v1", "status": "geometry_validated" if valid else "needs_repair",
        "source_sha256": source_hash, "source_provenance_sha256": provenance_hash,
        "edited_blend_sha256": blend_hash, "review_sha256": digest(args.review),
        "handoff_sha256": digest(args.handoff), "corrected_sha256": digest(corrected),
        "validation_sha256": digest(args.out / "validation.json"), "model_id": data.get("model_id") if valid else None,
        "boundary_face_counts": dict(counts), "clinical_validation": False, "simulation_ready": False})


def main():
    parser = argparse.ArgumentParser()
    commands = parser.add_subparsers(dest="mode", required=True)
    p = commands.add_parser("prepare")
    r = commands.add_parser("reimport")
    for sub in (p, r):
        for name in ("source", "provenance", "out"):
            sub.add_argument(f"--{name}", type=Path, required=True)
    for name in ("handoff", "review", "blend", "mcp"):
        r.add_argument(f"--{name}", type=Path, required=True)
    args = parser.parse_args(sys.argv[sys.argv.index("--") + 1:])
    (prepare if args.mode == "prepare" else reimport)(args)


if __name__ == "__main__":
    main()
