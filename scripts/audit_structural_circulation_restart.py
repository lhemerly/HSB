#!/usr/bin/env python3
"""Independently audit the synthetic raw structural/circulation restart fixtures."""
import hashlib
import json
import math
import struct
import sys
from pathlib import Path

import numpy as np


def digest(data):
    return hashlib.sha256(data).hexdigest()


def structural(directory):
    layout = (directory / 'layout.bin').read_bytes()
    split = (directory / 'split.bin').read_bytes()
    final = (directory / 'resumed.bin').read_bytes()
    assert final == (directory / 'uninterrupted.bin').read_bytes()
    assert layout[:8] == b'HEMODL01'
    n, nc = struct.unpack_from('<QQ', layout, 8)
    young, poisson, lame, mu, rel, absolute, max_strain = struct.unpack_from('<7d', layout, 24)
    assert n == 4 and nc == 1 and len(layout) == 112 + n * 59 + nc * 16
    assert all(math.isfinite(x) for x in (young, poisson, lame, mu, rel, absolute, max_strain))
    assert math.isclose(mu, young / (2. * (1. + poisson)), rel_tol=1e-14)
    assert math.isclose(lame, young * poisson / ((1. + poisson) * (1. - 2. * poisson)), rel_tol=1e-14)
    points, mass, fixed = [], [], []
    position = 112
    for _ in range(n):
        x, y, z, m, dx, dy, dz = struct.unpack_from('<7d', layout, position)
        flags = tuple(layout[position + 56:position + 59])
        assert all(f in (0, 1) for f in flags)
        assert m > 0 and all(math.isfinite(a) for a in (x, y, z, m, dx, dy, dz))
        points.append((x, y, z)); mass.append(m); fixed.append(flags)
        position += 59
    cells = []
    for _ in range(nc):
        cell = struct.unpack_from('<4I', layout, position)
        assert len(set(cell)) == 4 and all(i < n for i in cell)
        cells.append(cell); position += 16
    assert position == len(layout)
    points = np.asarray(points); mass = np.asarray(mass); fixed = np.asarray(fixed, dtype=bool)

    def inspect(blob):
        assert blob[:8] == b'HEMODS01' and struct.unpack_from('<Q', blob, 8)[0] == n
        assert len(blob) == 40 + 96 * n
        time, saved_kinetic, saved_strain = struct.unpack_from('<3d', blob, 16)
        fields = np.asarray(struct.unpack_from(f'<{12*n}d', blob, 40)).reshape(4, n, 3)
        assert np.isfinite(fields).all() and math.isfinite(time) and time >= 0
        displacement, velocity, acceleration, force = fields
        assert np.all(displacement[fixed] == 0) and np.all(velocity[fixed] == 0) and np.all(acceleration[fixed] == 0)
        kinetic = float(np.sum(0.5 * mass[:, None] * velocity * velocity))
        internal = np.zeros((n, 3)); strain_energy = 0.0
        for cell in cells:
            vertices = points[list(cell)]
            affine = np.column_stack((np.ones(4), vertices))
            gradients = np.linalg.inv(affine)[1:, :].T
            volume = abs(float(np.linalg.det((vertices[1:] - vertices[0]).T))) / 6.
            gradient_u = displacement[list(cell)].T @ gradients
            strain = 0.5 * (gradient_u + gradient_u.T)
            stress = 2. * mu * strain + lame * np.trace(strain) * np.eye(3)
            strain_energy += 0.5 * volume * float(np.sum(stress * strain))
            for local, vertex in enumerate(cell): internal[vertex] += volume * (stress @ gradients[local])
        residual = mass[:, None] * acceleration + internal - force
        free_residual = float(np.linalg.norm(residual[~fixed]))
        assert abs(kinetic - saved_kinetic) <= max(1e-18, abs(saved_kinetic) * 1e-12)
        assert abs(strain_energy - saved_strain) <= max(1e-18, abs(saved_strain) * 1e-12)
        assert free_residual <= 1e-9
        return {'time_s': time, 'kinetic_j': saved_kinetic, 'strain_energy_j': saved_strain,
                'independent_kinetic_error_j': abs(kinetic-saved_kinetic),
                'independent_strain_energy_error_j': abs(strain_energy-saved_strain),
                'independent_free_force_residual_n': free_residual, 'sha256': digest(blob)}
    first, last = inspect(split), inspect(final)
    assert math.isclose(first['time_s'], 0.007, rel_tol=0., abs_tol=1e-15)
    assert math.isclose(last['time_s'], 0.02, rel_tol=0., abs_tol=1e-15)
    return {'layout_bytes': len(layout), 'state_bytes': len(final), 'layout_sha256': digest(layout),
            'split': first, 'final': last, 'restart_exact': True}


def circulation(directory):
    layout = (directory / 'layout.bin').read_bytes()
    split = (directory / 'split.bin').read_bytes()
    final = (directory / 'resumed.bin').read_bytes()
    assert final == (directory / 'uninterrupted.bin').read_bytes()
    assert layout[:8] == b'HEMOCL01'

    def inspect(blob):
        assert blob[:8] == b'HEMOCS01'
        n, netlen = struct.unpack_from('<QQ', blob, 8)
        assert n == 2 and len(blob) == 24 + 8*n + netlen and netlen >= 8 and (netlen-8) % 16 == 0
        volumes = struct.unpack_from(f'<{n}d', blob, 24)
        time = struct.unpack_from('<d', blob, 24 + 8*n)[0]
        cells = np.asarray(struct.unpack_from(f'<{(netlen-8)//8}d', blob, 24 + 8*n + 8)).reshape(-1, 2)
        assert math.isfinite(time) and time >= 0 and all(math.isfinite(x) and x > 0 for x in volumes)
        assert np.isfinite(cells).all() and np.all(cells[:, 0] > 0)
        return {'time_s': time, 'circuit_volumes_m3': list(volumes), 'network_cells': len(cells),
                'minimum_area_m2': float(np.min(cells[:, 0])), 'sha256': digest(blob)}
    first, last = inspect(split), inspect(final)
    assert first['network_cells'] == last['network_cells'] == 16
    assert math.isclose(first['time_s'], 0.0005, rel_tol=0., abs_tol=1e-15)
    assert math.isclose(last['time_s'], 0.0012, rel_tol=0., abs_tol=1e-15)
    return {'layout_bytes': len(layout), 'state_bytes': len(final), 'layout_sha256': digest(layout),
            'split': first, 'final': last, 'restart_exact': True}


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: audit_structural_circulation_restart.py FIXTURE_DIR OUTPUT_JSON')
    root = Path(sys.argv[1]); output = Path(sys.argv[2])
    result = {'structural': structural(root / 'structural'), 'circulation': circulation(root / 'circulation'),
              'numpy_version': np.__version__,
              'scope': 'Synthetic raw component fixtures; independent structural integration and schema checks, not authentication or a complete coupled FSI checkpoint.'}
    output.write_text(json.dumps(result, indent=2, sort_keys=True) + '\n')
    print('independent component restart audit passed')


if __name__ == '__main__':
    main()
