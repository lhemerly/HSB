#!/usr/bin/env python3
"""Rasterize an explicitly ordered public contour set for research."""
import argparse
import hashlib
from io import BytesIO
import json
import math
import os
from pathlib import Path
import re

import numpy as np
from matplotlib.path import Path as Polygon


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--image-nrrd', type=Path, required=True, help='raw 3D LPS float NRRD exported from the matching DICOM phase')
    parser.add_argument('--contours', type=Path, required=True, help='directory of Sunnybrook inner/outer contour text files')
    parser.add_argument('--slice-instances', required=True, help='comma-separated instance numbers in physical NRRD z order; caller must verify mapping')
    boundary = parser.add_mutually_exclusive_group(required=True)
    boundary.add_argument('--discard-boundary-slices', action='store_true', help='explicitly discard first and last contour planes (legacy preclinical mode)')
    boundary.add_argument('--keep-all-slices', action='store_true', help='retain all acquired image planes and all matching annotations')
    parser.add_argument('--contour-kind', choices=['auto', 'manual'], default='auto')
    parser.add_argument('--pixel-origin', choices=['zero-based', 'one-based'], default='zero-based')
    parser.add_argument('--unannotated-background', action='store_true', help='explicitly treat planes with neither inner nor outer annotation as background; one missing contour still rejects')
    parser.add_argument('--blood-pool-label', type=int, help='optional distinct label 2..255 for the inner expert contour fill; wall stays label 1')
    parser.add_argument('--allow-crossing-contours', action='store_true', help='allow inner pixels outside the outer contour; research only')
    parser.add_argument('--output', type=Path, required=True, help='new private directory')
    args = parser.parse_args()
    if args.contour_kind == 'manual' and (not args.keep_all_slices or args.pixel_origin != 'one-based'):
        raise ValueError('publisher manual contours require one-based pixel centers and all acquired slices')
    if args.blood_pool_label is not None and (not 2 <= args.blood_pool_label <= 255 or args.contour_kind != 'manual' or args.allow_crossing_contours):
        raise ValueError('blood-pool labels require manual contours, label 2..255 and no allowed crossings')
    raw = args.image_nrrd.read_bytes()
    if len(raw) > 32_000_000 or b'\n\n' not in raw:
        raise ValueError('invalid or oversized input NRRD')
    header, pixels = raw.split(b'\n\n', 1)
    lines = header.decode('ascii').splitlines()
    if lines[0] != 'NRRD0005':
        raise ValueError('expected NRRD0005')
    fields = {}
    for line in lines[1:]:
        if line.startswith('#'):
            continue
        key, value = line.split(': ', 1)
        if key in fields:
            raise ValueError('duplicate NRRD field')
        fields[key] = value
    if fields.get('type') != 'float' or fields.get('dimension') != '3' or fields.get('encoding') != 'raw' or fields.get('endian') != 'little' or fields.get('space') != 'left-posterior-superior':
        raise ValueError('expected raw little-endian float LPS NRRD')
    for key in ('space directions', 'space origin', 'space units'):
        if key not in fields:
            raise ValueError('missing NRRD geometry')
    dims = tuple(int(n) for n in fields['sizes'].split())
    if len(dims) != 3 or min(dims) < 3 or math.prod(dims) > 4_000_000 or len(pixels) != 4 * math.prod(dims):
        raise ValueError('invalid image dimensions or byte count')
    instance_parts = args.slice_instances.split(',')
    if any(not re.fullmatch(r'[1-9][0-9]{0,3}', n) for n in instance_parts):
        raise ValueError('invalid instance number')
    instances = [int(n) for n in instance_parts]
    if len(instances) != dims[2] or len(set(instances)) != len(instances):
        raise ValueError('instance list must be unique and match z dimension')
    xdim, ydim, zdim = dims
    yy, xx = np.mgrid[0:ydim, 0:xdim]
    offset = 1 if args.pixel_origin == 'one-based' else 0
    yy, xx = yy + offset, xx + offset
    points = np.column_stack((xx.ravel(), yy.ravel()))
    mask = np.zeros((zdim, ydim, xdim), dtype=np.uint8)
    contours = []
    outside_count = 0
    boundary_pixel_count = 0
    unannotated_planes = []
    for z, instance in enumerate(instances):
        if args.discard_boundary_slices and z in (0, zdim - 1):
            continue
        names = [f'IM-0001-{instance:04d}-{side}contour-{args.contour_kind}.txt' for side in ('i', 'o')]
        present = [(args.contours / name).is_file() for name in names]
        if not any(present) and args.unannotated_background:
            unannotated_planes.append(z)
            continue
        if not all(present):
            raise ValueError('missing inner/outer annotation pair; never infer one contour from another')
        areas = []
        for name in names:
            data = (args.contours / name).read_bytes()
            if len(data) > 1_000_000:
                raise ValueError('contour exceeds size limit')
            vertices = np.loadtxt(BytesIO(data), dtype=np.float64, ndmin=2)
            if (vertices.shape[1] != 2 or not 3 <= len(vertices) <= 20_000 or not np.isfinite(vertices).all()
                    or (vertices[:, 0] < offset - 0.5).any() or (vertices[:, 0] > xdim + offset - 0.5).any()
                    or (vertices[:, 1] < offset - 0.5).any() or (vertices[:, 1] > ydim + offset - 0.5).any()):
                raise ValueError('invalid contour coordinates')
            polygon = Polygon(np.vstack([vertices, vertices[0]]))
            inside = polygon.contains_points(points).reshape(ydim, xdim)
            if args.contour_kind == 'manual':
                # Matplotlib leaves points exactly on polygon edges undefined.
                # The manual mode explicitly includes both inner/outer edges;
                # subtracting the inner fill therefore excludes its boundary.
                edge = np.zeros_like(inside)
                for i in range(len(vertices)):
                    x1, y1 = vertices[i - 1]
                    x2, y2 = vertices[i]
                    length = math.hypot(x2 - x1, y2 - y1)
                    if length:
                        edge |= ((np.abs((xx - x1) * (y2 - y1) - (yy - y1) * (x2 - x1)) <= 1e-9 * length)
                                 & (xx >= min(x1, x2)) & (xx <= max(x1, x2))
                                 & (yy >= min(y1, y2)) & (yy <= max(y1, y2)))
                boundary_pixel_count += int(edge.sum())
                inside |= edge
            areas.append(inside)
            contours.append({'name': name, 'sha256': hashlib.sha256(data).hexdigest()})
        inner, outer = areas
        outside_count += int(np.count_nonzero(inner & ~outer))
        mask[z] = outer & ~inner
        if args.blood_pool_label is not None:
            mask[z][inner] = args.blood_pool_label
    if outside_count and not args.allow_crossing_contours:
        raise ValueError('inner contour has pixels outside outer contour; inspect or explicitly acknowledge')
    if not mask.any():
        raise ValueError('empty contour mask')
    nrrd_header = header.replace(b'type: float\n', b'type: unsigned char\n')
    if nrrd_header == header:
        raise ValueError('unsupported type field layout')
    output = nrrd_header + b'\n\n' + mask.tobytes()
    receipt = {'schema': 'heart-sunnybrook-contour-mask-v1', 'scope': 'public research contour preparation; not anatomy or clinical validation', 'image_nrrd_sha256': hashlib.sha256(raw).hexdigest(), 'mask_sha256': hashlib.sha256(output).hexdigest(), 'slice_instances_caller_asserted_in_z_order': instances, 'contour_files': contours, 'contour_kind': args.contour_kind, 'pixel_origin': args.pixel_origin, 'pixel_convention_caller_asserted': f'integer x=column, y=row; {args.pixel_origin} pixel centers', 'excluded_boundary_planes': [0, zdim - 1] if args.discard_boundary_slices else [], 'unannotated_planes_treated_as_background': unannotated_planes, 'unannotated_background_explicitly_allowed': args.unannotated_background, 'inner_pixels_outside_outer': outside_count, 'crossings_explicitly_allowed': args.allow_crossing_contours, 'foreground_voxels': int(mask.sum()), 'limitations': 'polygon fill on pixel centers; boundary contour pixels may be ambiguous; no registration or segmentation validation; absent contours imply background only when explicitly selected'}
    receipt['contour_edge_policy'] = 'include_inner_and_outer_edges' if args.contour_kind == 'manual' else 'legacy_matplotlib_undefined_on_edges'
    receipt['edge_distance_tolerance_pixels'] = 1e-9 if args.contour_kind == 'manual' else None
    receipt['contour_boundary_pixel_hits'] = boundary_pixel_count
    receipt['foreground_voxels'] = int(np.count_nonzero(mask == 1))
    receipt['blood_pool_label'] = args.blood_pool_label
    receipt['blood_pool_voxels'] = int(np.count_nonzero(mask == args.blood_pool_label)) if args.blood_pool_label is not None else 0
    os.mkdir(args.output, 0o700)
    for name, contents in [('mask.nrrd', output), ('preparation.json', (json.dumps(receipt, indent=2) + '\n').encode())]:
        fd = os.open(args.output / name, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
        with os.fdopen(fd, 'wb') as stream:
            stream.write(contents)
    print('Saved private contour mask; inner pixels outside outer:', outside_count)


if __name__ == '__main__':
    main()
