#!/usr/bin/env python3
"""Independent scalar reconstruction of the link transverse localization."""
import argparse
import gzip
import hashlib
import json
import math
import struct
from pathlib import Path


DIRECTIONS = ((0, 0, 0), (1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0),
              (0, 0, 1), (0, 0, -1), (1, 1, 0), (-1, -1, 0), (1, -1, 0),
              (-1, 1, 0), (1, 0, 1), (-1, 0, -1), (1, 0, -1), (-1, 0, 1),
              (0, 1, 1), (0, -1, -1), (0, 1, -1), (0, -1, 1))
WEIGHTS = [struct.unpack('<f', struct.pack('<f', x))[0] for x in
           [1 / 3] + [1 / 18] * 6 + [1 / 36] * 12]
L, H, RHO, MU, G, T = .016, .004, 1060., .004, 100., .2


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    p = argparse.ArgumentParser()
    p.add_argument('diagnostic', type=Path)
    p.add_argument('fixtures', type=Path)
    p.add_argument('replays', type=Path)
    p.add_argument('output', type=Path)
    a = p.parse_args()
    d = json.loads(a.diagnostic.read_text())
    if d['schema'] != 'pressure-link-transverse-localization-v1':
        raise ValueError('unexpected diagnostic schema')
    for path, expected in d['input_sha256'].items():
        if sha(Path(path)) != expected:
            raise ValueError('diagnostic input changed: ' + path)
    coeff = [(k, math.exp(-(MU / RHO) * (k * math.pi / H)**2 * T) / k**3)
             for k in range(1, 4000, 2)]
    results = {}
    for name, observed in d['cases'].items():
        fixture = a.fixtures / name
        replay = a.replays / name
        r = json.loads((fixture / 'report.json').read_text())
        raw_idx = (fixture / 'indices.u32').read_bytes()
        idx = [v[0] for v in struct.iter_unpack('<I', raw_idx)]
        with gzip.open(replay / 'terminal.f64.gz', 'rb') as f:
            raw = f.read()
        if len(raw) % (19 * 8):
            raise ValueError('incomplete terminal population')
        populations = list(struct.iter_unpack('<19d', raw))
        if len(idx) != 4 * len(populations):
            raise ValueError('incorrect periodic layout')
        nx, ny, nz = r['dimensions']
        if nz != 4 or r['phase_x_h'] != .17 or r['phase_y_h'] != -.23:
            raise ValueError('unexpected geometry')
        radial = [0.] * 4; axial = [0.] * 4; counts_r = [0] * 4; counts_a = [0] * 4
        signed_r = [0.] * 4; signed_a = [0.] * 4; reference2 = 0.; energy = 0.; count = 0
        for pos, index in enumerate(idx):
            x = (index % nx + .5 - nx / 2 + .17) * r['spacing_m']
            y = ((index // nx) % ny + .5 - ny / 2 - .23) * r['spacing_m']
            s = x * r['cos'] + y * r['sin'] + L / 2
            t = -x * r['sin'] + y * r['cos'] + H / 2
            if not (0 < s < L and 0 < t < H and .25 * L <= s <= .75 * L):
                continue
            f = [v + w for v, w in zip(populations[pos % len(populations)], WEIGHTS)]
            density = sum(f)
            vx = sum(v * c[0] for v, c in zip(f, DIRECTIONS)) / density * r['spacing_m'] / r['timestep_s']
            vy = sum(v * c[1] for v, c in zip(f, DIRECTIONS)) / density * r['spacing_m'] / r['timestep_s']
            vz = sum(v * c[2] for v, c in zip(f, DIRECTIONS)) / density * r['spacing_m'] / r['timestep_s']
            cross = -vx * r['sin'] + vy * r['cos']; e = cross * cross + vz * vz
            i = min(int(4 * t / H), 3); j = min(int(4 * (s - .25 * L) / (.5 * L)), 3)
            radial[i] += e; axial[j] += e; counts_r[i] += 1; counts_a[j] += 1
            signed_r[i] += cross; signed_a[j] += cross; energy += e; count += 1
            series = math.fsum(math.sin(t / H * k * math.pi) * c for k, c in coeff)
            reference = G * t * (H - t) / (2 * MU) - 4 * G * H**2 / (MU * math.pi**3) * series
            reference2 += reference * reference
        def close(x, y):
            return math.isclose(x, y, rel_tol=2e-11, abs_tol=1e-18)
        if count != observed['sample_count'] or not close(energy, observed['transverse_energy_m2_s2']):
            raise ValueError('independent total mismatch: ' + name)
        if not close(math.sqrt(energy / reference2), observed['transverse_fraction']):
            raise ValueError('independent normalized metric mismatch: ' + name)
        for rows, energies, counts, signed in ((observed['radial_quarters'], radial, counts_r, signed_r),
                                                (observed['axial_middle_half_quarters'], axial, counts_a, signed_a)):
            for i, row in enumerate(rows):
                if row['count'] != counts[i] or not close(row['energy'], energies[i]):
                    raise ValueError('independent partition mismatch: ' + name)
                if counts[i] and not close(row['signed_transverse_mean_m_s'], signed[i] / counts[i]):
                    raise ValueError('independent signed mean mismatch: ' + name)
        results[name] = {'count': count, 'transverse_fraction': math.sqrt(energy / reference2),
                         'energy': energy, 'radial_energy': radial, 'axial_energy': axial}
    with a.output.open('x') as f:
        json.dump({'schema': 'pressure-link-transverse-localization-audit-v1',
                   'diagnostic_sha256': sha(a.diagnostic), 'audit_script_sha256': sha(Path(__file__)),
                   'status': 'passed', 'clinical_validation': False, 'cases': results}, f, indent=2, allow_nan=False)
        f.write('\n')


if __name__ == '__main__':
    main()
