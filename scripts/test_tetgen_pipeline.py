#!/usr/bin/env python3
"""Opt-in end-to-end control using a trusted external TetGen executable."""
import argparse
import json
from pathlib import Path
import subprocess
import tempfile

from audit_tetgen_surface import audit, points, rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--tetgen', required=True, type=Path)
    parser.add_argument('--surface-to-smesh', required=True, type=Path)
    parser.add_argument('--tetgen-to-vtu', required=True, type=Path)
    args = parser.parse_args()
    tools = {name: str(value.resolve()) for name, value in vars(args).items()}
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp)
        vtp = p / 'tetra.vtp'
        vtp.write_text('''<?xml version="1.0"?><VTKFile type="PolyData" version="0.1" byte_order="LittleEndian"><PolyData><Piece NumberOfPoints="4" NumberOfPolys="4" NumberOfVerts="0" NumberOfLines="0" NumberOfStrips="0"><Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">0 0 0 1000 0 0 0 1000 0 0 0 1000</DataArray></Points><Polys><DataArray type="Int32" Name="connectivity" format="ascii">0 2 1 0 1 3 0 3 2 1 2 3</DataArray><DataArray type="Int32" Name="offsets" format="ascii">3 6 9 12</DataArray></Polys></Piece></PolyData></VTKFile>''')
        smesh = p / 'tetra.smesh'
        command = [tools['surface_to_smesh'], str(vtp), '.001', str(smesh)]
        subprocess.run(command, check=True, capture_output=True, text=True, timeout=90)
        it = iter(rows(smesh))
        coords = points(it, next(it))
        assert sorted(coords.tolist()) == sorted([[0,0,0],[1,0,0],[0,1,0],[0,0,1]])
        saved = smesh.read_bytes()
        assert subprocess.run(command, capture_output=True, timeout=90).returncode != 0 and smesh.read_bytes() == saved
        subprocess.run([tools['tetgen'], '-pY', str(smesh)], check=True, capture_output=True, timeout=90)
        prefix = p / 'tetra.1'
        report = audit(smesh, prefix)
        assert all(report['checks'].values()), report['checks']
        assert abs(report['signed_tetrahedron_volume_m3'] - 1/6) < 1e-14
        out = p / 'converted'
        command = [tools['tetgen_to_vtu'], str(prefix)+'.node', str(prefix)+'.ele', '1', str(out)]
        subprocess.run(command, check=True, capture_output=True, timeout=90)
        info = json.loads((out / 'conversion.json').read_text())
        assert info['vertices'] == 4 and info['tetrahedra'] == 1 and abs(info['volume_m3']-1/6) < 1e-14
        assert out.stat().st_mode & 0o777 == 0o700
        assert all(f.stat().st_mode & 0o777 == 0o600 for f in out.iterdir())
        assert subprocess.run(command, capture_output=True, timeout=90).returncode != 0
        bad = p / 'bad.ele'
        bad.write_text('1 4 0\n0 0 1 2 999\n')
        rejected = p / 'rejected'
        result = subprocess.run([tools['tetgen_to_vtu'], str(prefix)+'.node', str(bad), '1', str(rejected)], capture_output=True, timeout=90)
        assert result.returncode != 0 and not rejected.exists()
    print('PASS: closed-surface unit conversion, external meshing, geometric audit, Rust volume import, no overwrite and malformed-connectivity rejection')


if __name__ == '__main__':
    main()
