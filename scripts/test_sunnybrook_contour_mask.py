#!/usr/bin/env python3
"""Exercise contour-import safety and independent mask checks on generated data."""
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest


class ContourMask(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.root = Path(self.tmp.name)
        self.contours = self.root / 'contours'
        self.contours.mkdir()
        self.image = self.root / 'image.nrrd'
        self.image.write_bytes(b'NRRD0005\ntype: float\ndimension: 3\nspace: left-posterior-superior\nsizes: 5 5 4\nspace directions: (1,0,0) (0,1,0) (0,0,1)\nspace units: "mm" "mm" "mm"\nendian: little\nencoding: raw\nspace origin: (0,0,0)\n\n' + bytes(5 * 5 * 4 * 4))
        for n in (2, 3):
            (self.contours / f'IM-0001-{n:04d}-ocontour-auto.txt').write_text('1 1\n3 1\n3 3\n1 3\n')
            (self.contours / f'IM-0001-{n:04d}-icontour-auto.txt').write_text('2 0\n4 0\n4 2\n2 2\n')
        self.env = dict(os.environ, MPLCONFIGDIR=str(self.root / 'mpl'))

    def command(self, out, *flags):
        return subprocess.run([sys.executable, 'scripts/prepare_sunnybrook_contour_mask.py', '--image-nrrd', str(self.image), '--contours', str(self.contours), '--slice-instances', '1,2,3,4', '--discard-boundary-slices', '--output', str(out), *flags], env=self.env, capture_output=True, text=True)

    def test_crossings_require_explicit_opt_in_and_are_audited(self):
        out = self.root / 'prepared'
        self.assertNotEqual(self.command(out).returncode, 0)
        self.assertFalse(out.exists())
        result = self.command(out, '--allow-crossing-contours')
        self.assertEqual(result.returncode, 0, result.stderr)
        receipt = json.loads((out / 'preparation.json').read_text())
        self.assertGreater(receipt['inner_pixels_outside_outer'], 0)
        self.assertEqual(receipt['excluded_boundary_planes'], [0, 3])
        self.assertEqual(out.stat().st_mode & 0o777, 0o700)
        self.assertTrue(all(f.stat().st_mode & 0o777 == 0o600 for f in out.iterdir()))
        self.assertNotEqual(self.command(out, '--allow-crossing-contours').returncode, 0)
        self.assertEqual(len((out / 'mask.nrrd').read_bytes().split(b'\n\n', 1)[1]), 100)

    def test_invalid_mapping_and_hash_mismatch_are_rejected(self):
        out = self.root / 'prepared'
        result = self.command(out, '--allow-crossing-contours', '--slice-instances', '1,1,3,4')
        self.assertNotEqual(result.returncode, 0)
        self.assertFalse(out.exists())
        result = self.command(out, '--allow-crossing-contours')
        self.assertEqual(result.returncode, 0, result.stderr)
        self.image.write_bytes(self.image.read_bytes() + b'X')
        result = subprocess.run([sys.executable, 'scripts/audit_sunnybrook_contour_mask.py', '--prepared', str(out), '--image-nrrd', str(self.image), '--contours', str(self.contours)], env=self.env, capture_output=True, text=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn('hash differs', result.stderr)

    def test_manual_one_based_edges_and_all_acquired_planes_are_explicit(self):
        for side, coordinates in [('o', '1 1\n3 1\n3 3\n1 3\n'), ('i', '2 2\n2.1 2\n2 2.1\n')]:
            (self.contours / f'IM-0001-0004-{side}contour-manual.txt').write_text(coordinates)
        out = self.root / 'manual'
        cmd = [sys.executable, 'scripts/prepare_sunnybrook_contour_mask.py', '--image-nrrd', str(self.image), '--contours', str(self.contours), '--slice-instances', '1,2,3,4', '--keep-all-slices', '--contour-kind', 'manual', '--pixel-origin', 'one-based', '--unannotated-background', '--output', str(out)]
        result = subprocess.run(cmd, env=self.env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        receipt = json.loads((out / 'preparation.json').read_text())
        self.assertEqual(receipt['foreground_voxels'], 8)
        self.assertEqual(receipt['excluded_boundary_planes'], [])
        self.assertEqual(receipt['unannotated_planes_treated_as_background'], [0, 1, 2])
        mask = (out / 'mask.nrrd').read_bytes().split(b'\n\n')[1]
        self.assertEqual(mask[75], 1)  # first pixel of the last acquired plane
        self.assertEqual(mask[75 + 6], 0)  # inner boundary is excluded from wall
        audit = [sys.executable, 'scripts/audit_sunnybrook_contour_mask.py', '--prepared', str(out), '--image-nrrd', str(self.image), '--contours', str(self.contours)]
        result = subprocess.run(audit, env=self.env, capture_output=True, text=True)
        self.assertEqual(result.returncode, 0, result.stderr)
        # A newly present half-pair invalidates the claimed unannotated background.
        (self.contours / 'IM-0001-0001-icontour-manual.txt').write_text('1 1\n2 1\n1 2\n')
        self.assertNotEqual(subprocess.run(audit, env=self.env, capture_output=True).returncode, 0)
        cmd[cmd.index(str(out))] = str(self.root / 'half-pair')
        self.assertNotEqual(subprocess.run(cmd, env=self.env, capture_output=True).returncode, 0)

    def test_manual_inner_region_is_a_distinct_label_and_preserves_the_wall(self):
        for side, coords in [('o', '1 1\n3 1\n3 3\n1 3\n'), ('i', '2 2\n2.1 2\n2 2.1\n')]:
            (self.contours / f'IM-0001-0002-{side}contour-manual.txt').write_text(coords)
        out=self.root/'paired'
        cmd=[sys.executable,'scripts/prepare_sunnybrook_contour_mask.py','--image-nrrd',str(self.image),'--contours',str(self.contours),'--slice-instances','1,2,3,4','--keep-all-slices','--contour-kind','manual','--pixel-origin','one-based','--unannotated-background','--blood-pool-label','2','--output',str(out)]
        result=subprocess.run(cmd,env=self.env,capture_output=True,text=True);self.assertEqual(result.returncode,0,result.stderr)
        r=json.loads((out/'preparation.json').read_text());self.assertEqual(r['foreground_voxels'],8);self.assertEqual(r['blood_pool_voxels'],1)
        pixels=(out/'mask.nrrd').read_bytes().split(b'\n\n')[1];self.assertEqual(pixels[25],1);self.assertEqual(pixels[25+6],2)
        result=subprocess.run([sys.executable,'scripts/audit_sunnybrook_contour_mask.py','--prepared',str(out),'--image-nrrd',str(self.image),'--contours',str(self.contours)],env=self.env,capture_output=True,text=True);self.assertEqual(result.returncode,0,result.stderr)


if __name__ == '__main__':
    unittest.main()
