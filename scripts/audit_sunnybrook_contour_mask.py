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
    if len(file_hashes) != 2 * (zdim - 2):
        raise ValueError('missing or duplicate contour file identity')
    yy, xx = np.mgrid[0:ydim, 0:xdim]
    outside, mismatches = 0, 0
    for z, instance in enumerate(instances):
        expected = np.zeros((ydim, xdim), dtype=bool)
        if z not in (0, zdim - 1):
            fills = []
            for side in ('i', 'o'):
                name = f'IM-0001-{instance:04d}-{side}contour-auto.txt'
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
                fills.append(inside)
            outside += int(np.count_nonzero(fills[0] & ~fills[1]))
            expected = fills[1] & ~fills[0]
        mismatches += int(np.count_nonzero(expected != image[z]))
    if mismatches or outside != receipt['inner_pixels_outside_outer'] or int(image.sum()) != receipt['foreground_voxels']:
        raise ValueError('independent mask or overlap count mismatch')
    print('Audited voxels:', math.prod(dims), 'mask differences:', mismatches, 'inner pixels outside outer:', outside)


if __name__ == '__main__':
    main()
