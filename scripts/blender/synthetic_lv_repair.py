"""Blender regression fixture matching make_lv_shell(1, false) in hemo-mcp/tests/heart_mcp.rs.

Run 'source OUTDIR', prepare the source GLB using heart_handoff, then run
'repair OUTDIR'. Only the deliberately reversed analytic apex facet is edited.
"""
from argparse import Namespace
import hashlib
import json
import math
from pathlib import Path
import sys
import bpy


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save_json(path, data):
    with path.open("x") as f:
        json.dump(data, f, indent=2)


def source(root):
    root.mkdir(parents=True, exist_ok=True)
    source_glb = root / "original.glb"
    if source_glb.exists():
        raise FileExistsError(source_glb)
    bpy.ops.wm.read_factory_settings(use_empty=True)
    vertices, faces, tags = [], [], []
    z_base = -.075 * math.cos(1.95)
    last = []
    n_theta, n_phi = 16, 8
    for tag, rx, rz in (("epi", .035, .075), ("lv_endo", .022, .058)):
        phi_max = math.acos(-z_base / rz)
        apex = len(vertices)
        vertices.append((0., 0., -rz))
        for p in range(1, n_phi + 1):
            phi = phi_max * p / n_phi
            start = len(vertices)
            for t in range(n_theta):
                a = math.tau * t / n_theta
                vertices.append((rx*math.sin(phi)*math.cos(a), rx*math.sin(phi)*math.sin(a),
                                 z_base if p == n_phi else -rz*math.cos(phi)))
            for t in range(n_theta):
                t_next = (t + 1) % n_theta
                a, b = start+t, start+t_next
                tris = [(apex,b,a)] if p == 1 else [(a-n_theta,b-n_theta,b),(a-n_theta,b,a)]
                for tri in tris:
                    faces.append(tri if tag == "epi" else tri[::-1])
                    tags.append(tag)
        last.append(start)
    outer, inner = last
    for t in range(n_theta):
        t_next = (t + 1) % n_theta
        faces.extend([(inner+t,outer+t,outer+t_next),(inner+t,outer+t_next,inner+t_next)])
        tags.extend(["base", "base"])
    # Record the known outward orientation before introducing a single winding fault.
    normal_reference = [vertices[i] for i in faces[0]]
    faces[0] = faces[0][::-1]
    mesh = bpy.data.meshes.new("Analytic LV wall")
    mesh.from_pydata(vertices, [], faces)
    mesh.update()
    obj = bpy.data.objects.new("Analytic LV wall", mesh)
    bpy.context.scene.collection.objects.link(obj)
    materials = ["epi", "lv_endo", "base"]
    for tag in materials:
        mesh.materials.append(bpy.data.materials.new(tag))
    for poly, tag in zip(mesh.polygons, tags):
        poly.material_index = materials.index(tag)
    bpy.ops.export_scene.gltf(filepath=str(source_glb.resolve()), export_format="GLB", export_yup=True,
                              export_normals=False, export_animations=False)
    save_json(root / "source.json", {
        "schema": "analytic-lv-regression-v1", "original_glb_sha256": sha(source_glb),
        "basis": "crates/hemo-mcp/tests/heart_mcp.rs::make_lv_shell(1,false), plus one known reversed face",
        "units": "m", "clinical_validation": False, "outward_facet_xyz_m": normal_reference})


def repair(root):
    bpy.ops.wm.open_mainfile(filepath=str((root / "handoff/editable.blend").resolve()),
                             load_ui=False, use_scripts=False)
    source_doc = json.loads((root / "source.json").read_text())
    target = source_doc["outward_facet_xyz_m"]
    def near(a, b):
        return all(abs(x-y) < 1e-7 for x, y in zip(a, b))
    matches = []
    counts = {}
    for ob in bpy.context.scene.objects:
        for poly in ob.data.polygons:
            tag = ob.data.materials[poly.material_index].name
            counts[tag] = counts.get(tag, 0) + 1
            coords = [ob.matrix_world @ ob.data.vertices[v].co for v in poly.vertices]
            if tag == "epi" and all(any(near(p, q) for q in coords) for p in target):
                matches.append((ob, poly, coords))
    if len(matches) != 1:
        raise ValueError("Synthetic fault not uniquely identified")
    ob, face, coords = matches[0]
    idx = next(i for i in range(3) if near(target[0], coords[i]))
    if not near(target[2], coords[(idx + 1) % 3]):
        raise ValueError("Unexpected synthetic source winding")
    face.flip()
    ob.data.update()
    edited = root / "edited.blend"
    if edited.exists():
        raise FileExistsError(edited)
    bpy.ops.wm.save_as_mainfile(filepath=str(edited.resolve()))
    save_json(root / "review.json", {
        "schema": "heart-blender-review-v1", "source_sha256": sha(root / "original.glb"),
        "source_provenance_sha256": sha(root / "source.json"), "edited_blend_sha256": sha(edited),
        "reviewer": "analytic fixture regression", "correction": "Restored a single reversed outer apical face in Blender",
        "semantic_basis": "Outer ellipsoid, inner ellipsoid and closing annulus are explicitly defined by the fixture.",
        "boundary_face_counts": counts})


def verify(root, mcp):
    sys.path.insert(0, str(Path(__file__).resolve().parent))
    from heart_handoff import native_import, reimport
    before = native_import(mcp, root / "original.glb")
    after = json.loads((root / "revision/validation.json").read_text())
    if before["status"] != "needs_repair" or not before["diagnostics"] or before["persisted"]:
        raise ValueError("Native intake failed to reject the known winding fault")
    if after["status"] != "valid" or not after["persisted"] or after["diagnostics"]:
        raise ValueError("Native intake failed to validate the corrected fixture")
    if before["anatomy_metrics"]["bounding_box_m"] != after["anatomy_metrics"]["bounding_box_m"]:
        raise ValueError("Unexpected change in fixture size or position")
    save_json(root / "original-validation.json", before)

    # A reviewed correction must reject an unrelated original or a stale edited file.
    review = json.loads((root / "review.json").read_text())
    for field, expected in (("source_sha256", "Source digest mismatch"),
                            ("edited_blend_sha256", "Review does not describe this .blend")):
        broken_review = root / f"mismatch-{field}.json"
        save_json(broken_review, {**review, field: "0"*64})
        bad_out = root / f"rejected-{field}"
        args = Namespace(source=root / "original.glb", provenance=root / "source.json",
                         blend=root / "edited.blend", handoff=root / "handoff/handoff.json",
                         review=broken_review, mcp=mcp, out=bad_out)
        try:
            reimport(args)
        except ValueError as err:
            if str(err) != expected or bad_out.exists():
                raise
        else:
            raise ValueError("Correction accepted an unrelated review")



if __name__ == "__main__":
    mode, *args = sys.argv[sys.argv.index("--") + 1:]
    {"source": source, "repair": repair, "verify": verify}[mode](*[Path(x).resolve() for x in args])
