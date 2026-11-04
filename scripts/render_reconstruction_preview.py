#!/usr/bin/env python3
"""Render actual DICOM pixels and exported cardiac surfaces without a display server.

Development-only dependencies: requirements-reconstruction-preview.txt.
The inputs must already share the original image grid; this performs no registration.
"""
import argparse
import hashlib
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import to_rgba
from matplotlib.patches import Patch
from mpl_toolkits.mplot3d.art3d import Poly3DCollection
import numpy as np
import pydicom
import SimpleITK as sitk
import vtk
from vtk.util.numpy_support import vtk_to_numpy

PARTS = {
    44: ("LV myocardium", "#e4b4a6", 0.20),
    45: ("Left atrium", "#f5a15b", 0.96),
    46: ("Left ventricle", "#ec686e", 0.96),
    47: ("Right atrium", "#7ecac4", 0.96),
    48: ("Right ventricle", "#72a9e7", 0.96),
    49: ("Ascending aorta", "#e7c95f", 0.96),
    50: ("Pulmonary artery", "#af91db", 0.96),
}
BACKGROUND = "#101923"
INK = "#edf1f5"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def source_slice(dicom, labelmap, slice_index=None):
    ds = pydicom.dcmread(dicom)
    pixels = ds.pixel_array
    if pixels.ndim == 2:
        pixels = pixels[None, ...]
    labels_image = sitk.ReadImage(str(labelmap))
    labels = sitk.GetArrayFromImage(labels_image)
    if ds.PhotometricInterpretation != "MONOCHROME2" or labels.shape != pixels.shape:
        raise ValueError("Require MONOCHROME2 and identical DICOM/labelmap voxel dimensions")
    if hasattr(ds, "PerFrameFunctionalGroupsSequence"):
        raise ValueError("This preview profile supports classic single/multiframe geometry only")
    orientation = np.asarray(ds.ImageOrientationPatient, dtype=float)
    directions = np.column_stack((orientation[:3], orientation[3:],
                                  np.cross(orientation[:3], orientation[3:])))
    spacing = [float(ds.PixelSpacing[1]), float(ds.PixelSpacing[0]),
               float(getattr(ds, "SpacingBetweenSlices", ds.SliceThickness))]
    expected = directions * np.asarray(spacing)
    actual = np.asarray(labels_image.GetDirection()).reshape(3, 3) * labels_image.GetSpacing()
    grid_error = float(np.max(np.abs(actual - expected)))
    origin_error = float(np.max(np.abs(np.asarray(labels_image.GetOrigin()) -
                                       np.asarray(ds.ImagePositionPatient, dtype=float))))
    if grid_error > 1e-5 or origin_error > 1e-4:
        raise ValueError("Source DICOM and labelmap geometry differ; registration is not performed")
    automatic_slice = slice_index is None
    if automatic_slice:
        lv = np.sum(labels == 46, axis=(1, 2))
        if not lv.any():
            raise ValueError("No LV blood-pool label for automatic slice selection")
        slice_index = int(np.argmax(lv))
    if not 0 <= slice_index < len(pixels):
        raise ValueError("Slice index out of range")
    raw = pixels[slice_index].astype(float)
    raw = raw * float(getattr(ds, "RescaleSlope", 1)) + float(getattr(ds, "RescaleIntercept", 0))
    low, high = np.percentile(raw, [1, 99.5])
    if not np.isfinite(raw).all() or high <= low:
        raise ValueError("Invalid source intensities")
    grayscale = np.clip((raw - low) / (high - low), 0, 1)
    return grayscale, labels[slice_index], {
        "dimensions_xyz": list(labels_image.GetSize()), "slice_index_zero_based": slice_index,
        "slice_count": len(pixels), "slice_selection": "maximum LV blood-pool area" if automatic_slice else "explicit",
        "window_percentiles": [1, 99.5], "window_values": [float(low), float(high)],
        "maximum_grid_coefficient_error_mm": grid_error, "maximum_origin_error_mm": origin_error,
        "dicom_sha256": sha(dicom), "labels_sha256": sha(labelmap),
    }


def surface_faces(directory, maximum_faces):
    meshes = []
    for label, (name, color, opacity) in PARTS.items():
        path = directory / f"label-{label}-surface.vtp"
        if not path.is_file():
            continue
        reader = vtk.vtkXMLPolyDataReader()
        reader.SetFileName(str(path)); reader.Update()
        triangulate = vtk.vtkTriangleFilter()
        triangulate.SetInputConnection(reader.GetOutputPort()); triangulate.Update()
        poly = triangulate.GetOutput()
        if not poly.GetNumberOfPolys():
            raise ValueError(f"Empty surface for label {label}")
        meshes.append((label, name, color, opacity, path, poly))
    if not meshes:
        raise ValueError("No exported label surfaces")
    original_total = sum(item[-1].GetNumberOfPolys() for item in meshes)
    reduction = max(0.0, 1 - maximum_faces / original_total)
    vertices, colors, records = [], [], []
    light = np.array([-.4, -.8, .7]); light /= np.linalg.norm(light)
    for label, name, color, opacity, path, original in meshes:
        poly = original
        if reduction:
            decimate = vtk.vtkQuadricDecimation()
            decimate.SetInputData(original); decimate.SetTargetReduction(reduction); decimate.Update()
            poly = decimate.GetOutput()
        points = vtk_to_numpy(poly.GetPoints().GetData()).astype(float) * 1000  # API LPS metres -> mm.
        packed = vtk_to_numpy(poly.GetPolys().GetData()).reshape(-1, 4)
        if not np.all(packed[:, 0] == 3) or not np.isfinite(points).all():
            raise ValueError("Require finite triangular surfaces")
        faces = points[packed[:, 1:]]
        normal = np.cross(faces[:, 1] - faces[:, 0], faces[:, 2] - faces[:, 0])
        lengths = np.linalg.norm(normal, axis=1)
        unit = np.divide(normal, lengths[:, None], out=np.zeros_like(normal), where=lengths[:, None] > 0)
        brightness = .48 + .52 * np.abs(unit @ light)
        rgba = np.tile(to_rgba(color, opacity), (len(faces), 1))
        rgba[:, :3] *= brightness[:, None]
        vertices.append(faces); colors.append(rgba)
        records.append({"label": label, "name": name, "source_sha256": sha(path),
                        "source_triangles": original.GetNumberOfPolys(), "render_triangles": len(faces)})
    return np.concatenate(vertices), np.concatenate(colors), records


def draw_slice(axis, grayscale, selected, title, overlay=False, show_title=True):
    axis.imshow(grayscale, cmap="gray", vmin=0, vmax=1, interpolation="nearest")
    if overlay:
        rgba = np.zeros((*selected.shape, 4))
        for label, (_, color, _) in PARTS.items():
            rgba[selected == label] = to_rgba(color, .5)
        axis.imshow(rgba, interpolation="nearest")
    if show_title:
        axis.set_title(title, color=INK, fontsize=14, loc="left", pad=14)
    axis.set_axis_off()


def draw_model(axis, faces, colors, show_title=True):
    axis.add_collection3d(Poly3DCollection(faces, facecolors=colors, edgecolors="none", zsort="average"))
    flat = faces.reshape(-1, 3)
    low, high = flat.min(0), flat.max(0)
    center = (low + high) / 2
    radius = max(high - low) * .55
    axis.set_xlim(center[0]-radius, center[0]+radius)
    axis.set_ylim(center[1]-radius, center[1]+radius)
    axis.set_zlim(center[2]-radius, center[2]+radius)
    axis.set_box_aspect([1, 1, 1], zoom=1.25); axis.view_init(elev=14, azim=-72)
    axis.set_proj_type("ortho"); axis.set_axis_off()
    if show_title:
        axis.set_title("Reconstructed 3D heart", color=INK, fontsize=14, loc="left", pad=14)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dicom", required=True, type=Path)
    parser.add_argument("--labels", required=True, type=Path)
    parser.add_argument("--surfaces", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path, help="New private artifact directory")
    parser.add_argument("--slice-index", type=int)
    parser.add_argument("--maximum-render-faces", type=int, default=40_000)
    parser.add_argument("--attribution", required=True, help="Dataset credit, DOI and image license")
    parser.add_argument("--model", required=True, help="Model/version for the figure caption")
    args = parser.parse_args()
    if args.maximum_render_faces < 100:
        parser.error("maximum-render-faces must be at least 100")
    args.output.mkdir(parents=True, exist_ok=False)
    grayscale, selected, receipt = source_slice(args.dicom, args.labels, args.slice_index)
    faces, colors, records = surface_faces(args.surfaces, args.maximum_render_faces)
    plt.rcParams.update({"font.family": "DejaVu Sans", "savefig.facecolor": BACKGROUND})
    legend = [Patch(facecolor=color, label=name) for label, (name, color, opacity) in PARTS.items()
              if any(item['label'] == label for item in records)]
    for filename, overlay in [("flat-dicom.png", False), ("slice-overlay.png", True)]:
        fig, axis = plt.subplots(figsize=(7, 7), facecolor=BACKGROUND)
        draw_slice(axis, grayscale, selected, "Original DICOM slice" if not overlay else "Predicted regions on the same slice", overlay)
        fig.subplots_adjust(left=.02, right=.98, top=.92, bottom=.10)
        fig.text(.02, .025, args.attribution, color="#9aaebe", fontsize=6, wrap=True)
        fig.savefig(args.output / filename, dpi=180); plt.close(fig)
    fig = plt.figure(figsize=(8, 8), facecolor=BACKGROUND)
    axis = fig.add_subplot(111, projection="3d", facecolor=BACKGROUND)
    draw_model(axis, faces, colors); fig.subplots_adjust(left=0, right=1, top=.95, bottom=.08)
    fig.text(.02, .025, args.attribution, color="#9aaebe", fontsize=6, wrap=True)
    fig.savefig(args.output / "heart-model.png", dpi=180); plt.close(fig)
    fig = plt.figure(figsize=(14, 8), facecolor=BACKGROUND)
    left = fig.add_axes([.025, .19, .45, .62])
    right = fig.add_axes([.49, .15, .50, .68], projection="3d", facecolor=BACKGROUND)
    draw_slice(left, grayscale, selected, "Original DICOM slice", show_title=False)
    draw_model(right, faces, colors, show_title=False)
    fig.text(.025, .955, "PUBLIC MRI DICOM → AUTOMATIC HEART RECONSTRUCTION", color=INK, fontsize=16, weight="bold")
    fig.text(.025, .913, f"Slice {receipt['slice_index_zero_based']+1}/{receipt['slice_count']}  ·  {args.model}  ·  unreviewed research prediction", color="#b2c1cf", fontsize=11)
    fig.text(.025, .855, "Original DICOM slice", color=INK, fontsize=14)
    fig.text(.52, .855, "Reconstructed 3D heart", color=INK, fontsize=14)
    fig.legend(handles=legend, loc="lower center", bbox_to_anchor=(.5,.104), ncol=4, frameon=False, labelcolor=INK, fontsize=9)
    fig.text(.025, .045, args.attribution, color="#9aaebe", fontsize=8, va="bottom", wrap=True)
    fig.savefig(args.output / "dicom-and-3d.png", dpi=180); plt.close(fig)
    receipt.update({"schema":"heart-public-dicom-reconstruction-render-v1", "surfaces":records,
                    "render_units":"LPS millimetres", "render_decimation":"Display-only quadric decimation; original backend surfaces unchanged.",
                    "clinical_validation":False, "attribution":args.attribution, "model":args.model})
    receipt["images"] = [{"file":p.name, "sha256":sha(p), "bytes":p.stat().st_size} for p in sorted(args.output.glob('*.png'))]
    (args.output / "render-receipt.json").write_text(json.dumps(receipt, indent=2)+'\n')
    (args.output / "ATTRIBUTION.txt").write_text(args.attribution+'\nModel: '+args.model+'\nResearch prediction; no anatomical or clinical validation claim.\n')
    print(json.dumps({"output":str(args.output), "slice":receipt["slice_index_zero_based"]+1,
                      "parts":len(records), "render_triangles":len(faces)}))


if __name__ == "__main__":
    main()
