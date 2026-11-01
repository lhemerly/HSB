#!/usr/bin/env python3
"""Independently audit a seeded mask against a HEART-exported raw NRRD volume.

Requires NumPy. The check is numerical and does not validate anatomy or clinical
use. Image-derived inputs must remain local and be handled as sensitive data.
"""
import argparse
from collections import deque
import hashlib
import json
from pathlib import Path
import numpy as np


def read_nrrd(path, kind):
    with path.open('rb') as f:
        magic = f.readline().strip()
        if magic != b'NRRD0005':
            raise ValueError('expected NRRD0005')
        header = {}
        for _ in range(100):
            line = f.readline(8193)
            if len(line) > 8192:
                raise ValueError('header line limit')
            if line in (b'\n', b'\r\n'):
                break
            key, sep, value = line.decode('ascii').rstrip('\r\n').partition(': ')
            if not sep or key in header:
                raise ValueError('invalid or repeated NRRD field')
            header[key] = value
        else:
            raise ValueError('header too long')
        if (header.get('type') != kind or header.get('dimension') != '3'
                or header.get('encoding') != 'raw'
                or header.get('space') != 'left-posterior-superior'
                or header.get('space units') != '"mm" "mm" "mm"'
                or (kind == 'float' and header.get('endian') != 'little')):
            raise ValueError('unsupported NRRD representation')
        dims = tuple(int(x) for x in header['sizes'].split())
        if len(dims) != 3 or min(dims) <= 0 or np.prod(dims, dtype=object) > 100_000_000:
            raise ValueError('invalid size')
        vector = lambda x: [float(v) for v in x.strip('()').split(',')]
        axes = np.array([vector(x) for x in header['space directions'].split()])
        origin = np.array(vector(header['space origin']))
        if axes.shape != (3, 3) or origin.shape != (3,) or not np.isfinite(axes).all() or not np.isfinite(origin).all():
            raise ValueError('invalid spatial geometry')
        dtype = np.dtype('<f4' if kind == 'float' else 'u1')
        payload = f.read(int(np.prod(dims, dtype=object))*dtype.itemsize+1)
        if len(payload) != int(np.prod(dims, dtype=object))*dtype.itemsize:
            raise ValueError('invalid payload length')
        return np.frombuffer(payload, dtype).reshape(dims[::-1]), axes, origin


def audit(volume_path, mask_path, config_path, report_path, surface_path):
    volume, axes, origin = read_nrrd(volume_path, 'float')
    mask, mask_axes, mask_origin = read_nrrd(mask_path, 'uchar')
    cfg, report = json.loads(config_path.read_text()), json.loads(report_path.read_text())
    if (hashlib.sha256(config_path.read_bytes()).hexdigest() != report['config_sha256']
            or list(volume.shape[::-1]) != report['input']['dimensions']
            or cfg['roi_min'] != report['roi_min'] or cfg['roi_max'] != report['roi_max_inclusive']
            or cfg['seed'] != report['seed']):
        raise ValueError('config or source dimensions disagree with report')
    xmin,ymin,zmin = cfg['roi_min']
    xmax,ymax,zmax = cfg['roi_max']
    sx,sy,sz = cfg['seed']
    if min(xmin,ymin,zmin) < 0 or not (xmin <= sx <= xmax < volume.shape[2] and ymin <= sy <= ymax < volume.shape[1] and zmin <= sz <= zmax < volume.shape[0]):
        raise ValueError('invalid ROI or seed')
    region = volume[zmin:zmax+1, ymin:ymax+1, xmin:xmax+1]
    if region.shape != mask.shape:
        raise ValueError('mask size mismatch')
    low, high = np.float32(cfg['threshold_low']), np.float32(cfg['threshold_high'])
    admitted = (region >= low) & (region <= high)
    seed = (sz-zmin, sy-ymin, sx-xmin)
    if not admitted[seed]:
        raise ValueError('seed not admitted')
    expected = np.zeros(region.shape, dtype=np.uint8)
    expected[seed] = 1
    queue = deque([seed])
    while queue:
        z,y,x = queue.popleft()
        for zz,yy,xx in ((z-1,y,x),(z+1,y,x),(z,y-1,x),(z,y+1,x),(z,y,x-1),(z,y,x+1)):
            if 0 <= zz < region.shape[0] and 0 <= yy < region.shape[1] and 0 <= xx < region.shape[2] and admitted[zz,yy,xx] and not expected[zz,yy,xx]:
                expected[zz,yy,xx] = 1
                queue.append((zz,yy,xx))
    if not np.array_equal(expected,mask) or int(expected.sum()) != report['selected_voxels']:
        raise ValueError('mask mismatch')
    if not np.allclose(mask_axes, axes, rtol=0, atol=1e-10) or not np.allclose(mask_origin, origin + np.array([xmin,ymin,zmin]) @ axes, rtol=0, atol=1e-10):
        raise ValueError('mask affine mismatch')
    if hashlib.sha256(mask_path.read_bytes()).hexdigest() != report['mask']['sha256']:
        raise ValueError('mask hash mismatch')
    if hashlib.sha256(surface_path.read_bytes()).hexdigest() != report['surface']['sha256']:
        raise ValueError('surface hash mismatch')
    print(f"Matched {mask.size} mask voxels, {int(expected.sum())} selected voxels, mask affine and output hashes.")


if __name__ == '__main__':
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ('volume','mask','config','report','surface'):
        parser.add_argument(name, type=Path)
    args=parser.parse_args()
    audit(args.volume,args.mask,args.config,args.report,args.surface)
