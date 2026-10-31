#!/usr/bin/env python3
"""Independently inspect a synthetic objective circulation checkpoint fixture."""
import hashlib
import json
import struct
import sys
from pathlib import Path
import numpy as np
from audit_tetra_fsi_checkpoint import envelope, fluid, solid, circulation


def decode(data):
    assert data[:8] == b'HEMOOC01' and struct.unpack_from('<II', data, 8) == (1, 0)
    history_len, inner_len = struct.unpack_from('<QQ', data, 48)
    assert len(data) == 64 + history_len + inner_len + 32
    assert hashlib.sha256(data[:-32]).digest() == data[-32:]
    history = json.loads(data[64:64 + history_len])
    meta, parts = envelope(data[64 + history_len:-32])
    assert history_len > 0 and inner_len > 0
    return history, meta, parts


def main():
    if len(sys.argv) != 3:
        raise SystemExit('usage: audit_objective_checkpoint.py FIXTURE_DIR OUTPUT_JSON')
    root = Path(sys.argv[1])
    names = ('split', 'uninterrupted', 'resumed', 'charged', 'charged-uninterrupted', 'charged-resumed')
    blobs = {name: (root / (name + '.bin')).read_bytes() for name in names}
    assert blobs['uninterrupted'] == blobs['resumed']
    assert blobs['charged-uninterrupted'] == blobs['charged-resumed']
    decoded = {name: decode(data) for name, data in blobs.items()}
    assert decoded['split'][0] == decoded['charged'][0]
    assert decoded['split'][2] == decoded['charged'][2]
    report = {}
    for name in ('split', 'uninterrupted', 'charged', 'charged-uninterrupted'):
        history, meta, parts = decoded[name]
        count = 2 if name.endswith('uninterrupted') else 1
        assert len(meta['steps']) == count
        ft, fv, fd = fluid(parts[0], parts[1])
        st, sd = solid(parts[2], parts[3])
        ct, cv, pressures, cd = circulation(parts[4], parts[5])
        last = meta['steps'][-1]
        assert ft == st == ct == last['time_s']
        assert history['dt_s'] == last['dt_s'] and last['fsi'] == meta['step']['diagnostics']
        n = struct.unpack_from('<Q', parts[3], 8)[0]
        fields = np.asarray(struct.unpack_from(f'<{12*n}d', parts[3], 40)).reshape(4, n, 3)
        old_u = np.asarray(history['old_displacement'], dtype=float)
        new_u = np.asarray(history['new_displacement'], dtype=float)
        old_v = np.asarray(history['old_velocity'], dtype=float)
        wall = np.asarray(history['old_wall_velocity'], dtype=float)
        assert old_u.shape == new_u.shape == old_v.shape == (n, 3)
        assert wall.ndim == 2 and wall.shape[1] == 3 and len(wall) > 0
        assert all(np.isfinite(x).all() for x in (old_u, new_u, old_v, wall))
        calculated_v = 2 * (new_u - old_u) / history['dt_s'] - old_v
        du = float(np.max(np.abs(new_u - fields[0])))
        dv = float(np.max(np.abs(calculated_v - fields[1])))
        assert du <= 1e-12 and dv <= 1e-8
        for port, pressure in zip(meta['ports'], last['port_pressures_pa']):
            assert abs(pressure - pressures[port['compartment']]) <= 1e-5
        for key in ('fsi_evaluations', 'network_evaluations', 'network_steps', 'network_attempts'):
            assert meta['usage'][key] == sum(step[key] for step in meta['steps'])
        mortar = meta['mortar_usage']; usage = meta['usage']['fsi_evaluations']
        assert mortar['admitted_work'] == usage * 305_000_000
        charged = name.startswith('charged')
        assert meta['retry_reservations']['fsi_evaluations'] == int(charged)
        assert mortar['retry_reserved_work'] == (305_000_000 if charged else 0)
        assert mortar['admitted_work'] + mortar['retry_reserved_work'] <= mortar['maximum_work']
        volume = (cv - meta['initial_circuit_volume_m3']) + (fv - meta['initial_fluid_volume_m3'])
        assert abs(volume - last['cumulative_volume_change_m3']) < 1e-18
        report[name] = {'bytes': len(blobs[name]), 'sha256': hashlib.sha256(blobs[name]).hexdigest(),
            'time_s': ft, 'fluid': fd, 'solid': sd, 'circulation': cd,
            'history_displacement_difference_m': du, 'history_newmark_velocity_difference_m_s': dv,
            'cumulative_volume_change_m3': volume, 'mortar_work': mortar,
            'retry_fsi_reservations': meta['retry_reservations']['fsi_evaluations']}
    report['ordinary_restart_bytes_equal'] = True
    report['charged_restart_bytes_equal'] = True
    report['numpy_version'] = np.__version__
    report['scope'] = 'Synthetic objective checkpoint; input and component checks, not an independent reconstruction of the objective transfer. Checksum is not authentication; no anatomical or clinical validation.'
    Path(sys.argv[2]).write_text(json.dumps(report, sort_keys=True, indent=2) + '\n')
    print('independent objective checkpoint audit passed')


if __name__ == '__main__':
    main()
