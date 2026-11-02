#!/usr/bin/env python3
"""Independently check the experimental contour raster against a ray-crossing fill."""
import argparse
import hashlib
from io import BytesIO
import json
import math
from pathlib import Path

import numpy as np


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--prepared', type=Path, required=True)
    p.add_argument('--image-nrrd', type=Path, required=True)
    p.add_argument('--contours', type=Path, required=True)
    args = p.parse_args()
    receipt = json.loads((args.prepared / 'preparation.json').read_text())
    mask_raw = (args.prepared / 'mask.nrrd').read_bytes()
    digest = lambda x: hashlib.sha256(x).hexdigest()
    if digest(mask_raw) != receipt['mask_sha256'] or digest(args.image_nrrd.read_bytes()) != receipt['image_nrrd_sha256']:
        raise ValueError('image or mask hash differs from preparation receipt')
    h, pixels = mask_raw.split(b'\n\n', 1)
    header = h.decode('ascii').splitlines()
    sizes = next(line[7:] for line in header if line.startswith('sizes: '))
    dims = [int(x) for x in sizes.split()]
    if len(dims) != 3 or min(dims) < 3 or math.prod(dims) > 4_000_000 or len(pixels) != math.prod(dims):
        raise ValueError('invalid mask dimensions')
    xdim, ydim, zdim = dims
    image = np.frombuffer(pixels, dtype=np.uint8).reshape(zdim, ydim, xdim)
    instances = receipt['slice_instances_caller_asserted_in_z_order']
    if len(instances) != zdim or len(set(instances)) != zdim:
        raise ValueError('invalid slice mapping')
    file_hashes = {x['name']: x['sha256'] for x in receipt['contour_files']}
    excluded = receipt['excluded_boundary_planes']
    background = receipt.get('unannotated_planes_treated_as_background', [])
    if (len(set(excluded + background)) != len(excluded + background)
            or any(not 0 <= z < zdim for z in excluded + background)
            or len(file_hashes) != 2 * (zdim - len(excluded) - len(background))):
        raise ValueError('missing or duplicate contour file identity')
    yy, xx = np.mgrid[0:ydim, 0:xdim]
    origin = receipt.get('pixel_origin', 'zero-based')
    if origin not in ('zero-based', 'one-based'):
        raise ValueError('unsupported pixel convention')
    offset = 1 if origin == 'one-based' else 0
    yy, xx = yy + offset, xx + offset
    outside, mismatches = 0, 0
    for z, instance in enumerate(instances):
        expected = np.zeros((ydim, xdim), dtype=bool)
        if z in background:
            if not receipt.get('unannotated_background_explicitly_allowed', False):
                raise ValueError('unannotated background was not explicitly allowed')
            if any((args.contours / f'IM-0001-{instance:04d}-{side}contour-{receipt.get("contour_kind", "auto")}.txt').exists() for side in ('i', 'o')):
                raise ValueError('annotated plane was treated as background')
        if z not in excluded + background:
            fills = []
            for side in ('i', 'o'):
                name = f'IM-0001-{instance:04d}-{side}contour-{receipt.get("contour_kind", "auto")}.txt'
                raw = (args.contours / name).read_bytes()
                if digest(raw) != file_hashes[name]:
                    raise ValueError('contour hash differs from receipt')
                vertices = np.loadtxt(BytesIO(raw), dtype=np.float64, ndmin=2)
                inside = np.zeros_like(expected)
                for i in range(len(vertices)):
                    x1, y1 = vertices[i - 1]
                    x2, y2 = vertices[i]
                    if y1 != y2:
                        inside ^= ((y1 > yy) != (y2 > yy)) & (xx < (x2 - x1) * (yy - y1) / (y2 - y1) + x1)
                if receipt.get('contour_edge_policy') == 'include_inner_and_outer_edges':
                    tolerance = receipt['edge_distance_tolerance_pixels']
                    if tolerance != 1e-9:
                        raise ValueError('unexpected edge-distance contract')
                    for i in range(len(vertices)):
                        start, end = vertices[i - 1], vertices[i]
                        dx, dy = end - start
                        length2 = dx * dx + dy * dy
                        if length2:
                            along = np.clip(((xx - start[0]) * dx + (yy - start[1]) * dy) / length2, 0., 1.)
                            distance2 = (xx - start[0] - along * dx)**2 + (yy - start[1] - along * dy)**2
                            inside |= distance2 <= tolerance**2
                fills.append(inside)
            outside += int(np.count_nonzero(fills[0] & ~fills[1]))
            expected = (fills[1] & ~fills[0]).astype(np.uint8)
            if receipt.get('blood_pool_label') is not None:
                label = receipt['blood_pool_label']
                if not isinstance(label, int) or not 2 <= label <= 255:
                    raise ValueError('invalid blood-pool label')
                expected[fills[0]] = label
        mismatches += int(np.count_nonzero(expected != image[z]))
    if mismatches or outside != receipt['inner_pixels_outside_outer'] or int(np.count_nonzero(image == 1)) != receipt['foreground_voxels']:
        raise ValueError('independent mask or overlap count mismatch')
    print('Audited voxels:', math.prod(dims), 'mask differences:', mismatches, 'inner pixels outside outer:', outside)


if __name__ == '__main__':
    main()
