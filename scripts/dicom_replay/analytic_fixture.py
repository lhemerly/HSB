"""Write a deterministic classic CT with an independently checked cuboid label.

The analytic solid occupies [2, 5] x [2, 4] x [1, 3] in zero-based voxel
coordinates. The reviewed mask is checked against the signal on every voxel.
Only synthetic intensities and identifiers are used.
"""
import hashlib
import json
import struct
from pathlib import Path


def element(group, tag, vr, value):
    if isinstance(value, str):
        value = value.encode('ascii')
    if len(value) % 2:
        value += b'\x00' if vr == 'UI' else b' '
    prefix = struct.pack('<HH', group, tag) + vr.encode('ascii')
    if vr in ('OB', 'OW'):
        return prefix + b'\x00\x00' + struct.pack('<I', len(value)) + value
    return prefix + struct.pack('<H', len(value)) + value


def create(root: Path):
    scan = root / 'dicom'
    scan.mkdir(parents=True)
    sop = '1.2.840.10008.5.1.4.1.1.2'
    uid = '1.2.826.0.1.3680043.10.543.91'
    series = uid + '.2'
    mask = bytearray(8 * 7 * 5)
    for z in range(1, 4):
        for y in range(2, 5):
            start = (z * 7 + y) * 8 + 2
            mask[start:start+4] = bytes([1]) * 4
    hashes = []
    for z in range(5):
        instance = uid + '.4.' + str(z + 1)
        meta = b''.join(element(2, k, vr, val) for k, vr, val in [
            (1, 'OB', bytes([0, 1])), (2, 'UI', sop), (3, 'UI', instance),
            (16, 'UI', '1.2.840.10008.1.2.1'), (18, 'UI', uid + '.5')])
        pixels = [700 if 1 < x < 6 and 1 < y < 5 and 0 < z < 4 else -1000
                  for y in range(7) for x in range(8)]
        assert bytes(int(p > 0) for p in pixels) == mask[z*56:(z+1)*56]
        fields = [(8, 22, 'UI', sop), (8, 24, 'UI', instance), (8, 96, 'CS', 'CT'),
                  (24, 80, 'DS', '2'), (32, 13, 'UI', uid + '.1'), (32, 14, 'UI', series),
                  (32, 19, 'IS', str(z+1)), (32, 50, 'DS', '4\\5\\' + str(6+2*z)),
                  (32, 55, 'DS', '1\\0\\0\\0\\1\\0'), (32, 82, 'UI', uid + '.3'),
                  (40, 2, 'US', 1), (40, 4, 'CS', 'MONOCHROME2'), (40, 16, 'US', 7),
                  (40, 17, 'US', 8), (40, 48, 'DS', '1.5\\1'), (40, 256, 'US', 16),
                  (40, 257, 'US', 16), (40, 258, 'US', 15), (40, 259, 'US', 1),
                  (0x7fe0, 16, 'OW', struct.pack('<56h', *pixels))]
        data = bytes(128) + b'DICM' + element(2, 0, 'UL', struct.pack('<I', len(meta))) + meta
        data += b''.join(element(g, k, vr, struct.pack('<H', v) if vr == 'US' else v)
                         for g, k, vr, v in fields)
        (scan / f'{z}.dcm').write_bytes(data)
        hashes.append(hashlib.sha256(data).hexdigest())
    labels = root / 'labels.nrrd'
    header = ('NRRD0005\ntype: uint8\ndimension: 3\nspace: left-posterior-superior\n'
              'sizes: 8 7 5\nspace directions: (1,0,0) (0,1.5,0) (0,0,2)\n'
              'space origin: (4,5,6)\nencoding: raw\n\n')
    labels.write_bytes(header.encode() + mask)
    manifest = dict(schema='heart-registered-labelmap-v1', series_uid=series,
                    source_sha256=sorted(hashes), labelmap_sha256=hashlib.sha256(labels.read_bytes()).hexdigest(),
                    labels={'1': 'analytic_cuboid'}, review_status='reviewed',
                    provenance='Analytic cuboid reference: all 280 mask voxels checked against independent CT threshold; 36 foreground.')
    path = root / 'manifest.json'
    path.write_text(json.dumps(manifest, indent=2) + '\n')
    return scan, labels, path
