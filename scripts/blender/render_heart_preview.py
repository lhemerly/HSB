"""Create a short turntable of a local metre-scale GLB. Requires Blender and ffmpeg."""
import argparse
import colorsys
import hashlib
import json
import math
from pathlib import Path
import subprocess
import sys
import tempfile

import bpy
from mathutils import Vector

sys.path.insert(0, str(Path(__file__).resolve().parent))
from heart_handoff import load_source


def render(source, movie):
    load_source(source)
    if movie.exists():
        raise FileExistsError(movie)
    bpy.ops.wm.read_factory_settings(use_empty=True)
    bpy.ops.import_scene.gltf(filepath=str(source.resolve()), merge_vertices=True)
    scene = bpy.context.scene
    meshes = sorted((ob for ob in scene.objects if ob.type == "MESH"), key=lambda ob: ob.name)
    points = [ob.matrix_world @ Vector(corner) for ob in meshes for corner in ob.bound_box]
    if not points:
        raise ValueError("No visible mesh")
    low, high = (Vector([f(p[k] for p in points) for k in range(3)]) for f in (min, max))
    center = (high + low) * 0.5
    span = max(high-low)
    if not math.isfinite(span) or span <= 0:
        raise ValueError("Invalid surface bounding box")

    for i, ob in enumerate(meshes):
        # Labels are shown in different colours. No anatomical roles are assigned by this renderer.
        rgb = colorsys.hsv_to_rgb((.98 + i*.165) % 1, .65, .83)
        ob.color = (*rgb, 1)
        for face in ob.data.polygons:
            face.use_smooth = True
    camera_data = bpy.data.cameras.new("Orbit")
    camera = bpy.data.objects.new("Orbit", camera_data)
    scene.collection.objects.link(camera)
    scene.camera = camera
    camera_data.type = "ORTHO"
    camera_data.ortho_scale = span * 1.7
    camera_data.clip_start, camera_data.clip_end = span*.001, span*10
    scene.render.engine = "BLENDER_WORKBENCH"
    shading = scene.display.shading
    shading.light = "STUDIO"
    shading.color_type = "OBJECT"
    shading.show_cavity = True
    shading.cavity_type = "WORLD"
    shading.show_shadows = False
    shading.background_type = "WORLD"
    scene.world = bpy.data.worlds.new("Backdrop")
    scene.world.color = (.018, .031, .053)
    scene.render.resolution_x = scene.render.resolution_y = 640
    scene.render.resolution_percentage = 100
    scene.render.image_settings.file_format = "PNG"
    scene.render.fps = 12
    scene.frame_start, scene.frame_end = 1, 72
    for i in range(1,73):
        angle = (i-1) * math.tau / 72 + .4
        camera.location = center + span * Vector((2.5*math.cos(angle), 2.5*math.sin(angle), .8))
        camera.rotation_euler = (center-camera.location).to_track_quat("-Z", "Y").to_euler()
        camera.keyframe_insert(data_path="location", frame=i)
        camera.keyframe_insert(data_path="rotation_euler", frame=i)
    movie.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix="heart-preview-", dir=movie.parent) as wd:
        scene.render.filepath = str(Path(wd).resolve() / "frame-")
        bpy.ops.render.render(animation=True)
        subprocess.run(["ffmpeg", "-v", "error", "-nostdin", "-n", "-framerate", "12", "-i",
                        str(Path(wd) / "frame-%04d.png"), "-frames:v", "72", "-c:v", "libx264",
                        "-vf", "drawtext=text='Research surface preview':fontcolor=white:fontsize=18:x=20:y=h-38",
                        "-preset", "medium", "-crf", "19", "-pix_fmt", "yuv420p",
                        "-movflags", "+faststart", str(movie.resolve())], check=True, timeout=180)
    print(json.dumps({"input_sha256": hashlib.sha256(source.read_bytes()).hexdigest(),
                      "video_sha256": hashlib.sha256(movie.read_bytes()).hexdigest(),
                      "objects": [ob.name for ob in meshes], "span_m": span,
                      "frames": 72, "fps": 12, "duration_s": 6}))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("source", type=Path)
    parser.add_argument("movie", type=Path)
    args = parser.parse_args(sys.argv[sys.argv.index("--")+1:])
    render(args.source, args.movie)
