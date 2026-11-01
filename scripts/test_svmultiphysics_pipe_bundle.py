"""Exercise a prepared offline pipe bundle with fake Docker, not a real solve.

Usage: python3 scripts/test_svmultiphysics_pipe_bundle.py BUNDLE_DIRECTORY
"""
import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest

if len(sys.argv) != 2:
    raise SystemExit(__doc__)
BUNDLE = Path(sys.argv.pop()).resolve()

class BundleTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.bundle = self.root/'bundle'
        shutil.copytree(BUNDLE,self.bundle)
        bindir = self.root/'bin'
        bindir.mkdir()
        fake = bindir/'docker'
        fake.write_text('''#!/usr/bin/env python3
import os, pathlib, sys
args = sys.argv[1:]
if args[0] == 'pull': print('FAKE image pull'); sys.exit(0)
if args[:2] == ['image','inspect']: print('[{"fake": true}]'); sys.exit(0)
assert args[0] == 'run' and args[args.index('--network')+1] == 'none' and args[args.index('--pull')+1] == 'never'
if os.environ['FAKE_MODE'] == 'fail': print('FAKE solver failure'); sys.exit(33)
if os.environ['FAKE_MODE'] == 'missing': print('FAKE no output'); sys.exit(0)
mount = args[args.index('--mount')+1]
assert mount.startswith('type=bind,src=') and mount.endswith(',dst=/case')
case = pathlib.Path(mount[len('type=bind,src='):-len(',dst=/case')])
raw = (case/'result_005.vtu').read_bytes()
if os.environ['FAKE_MODE'] == 'time':
    marker = b'<UnstructuredGrid>'
    assert raw.count(marker) == 1
    raw = raw.replace(marker, marker+b'<FieldData><DataArray Name="TimeValue" type="Float64" NumberOfTuples="1" format="ascii">0.0005</DataArray></FieldData>')
(case/'1-procs').mkdir()
(case/'1-procs/result_005.vtu').write_bytes(raw)
print('FAKE solver: fixture only, not svMultiPhysics')
''')
        fake.chmod(0o755)
        fake_id = bindir/'id'
        fake_id.write_text('#!/bin/sh\nprintf \"1000\\n\"\n')
        fake_id.chmod(0o755)
        self.env = dict(os.environ,PATH=str(bindir)+os.pathsep+os.environ['PATH'])
    def run_bundle(self,name,mode):
        env = dict(self.env, FAKE_MODE=mode)
        output = self.root/name
        result = subprocess.run(['bash',self.bundle/'scripts/run_svmultiphysics_pipe_offline.sh',output],env=env,capture_output=True,text=True)
        return result,output
    def test_fake_run_without_time_is_not_accepted(self):
        result,output = self.run_bundle('absent','absent')
        self.assertNotEqual(result.returncode,0,result.stdout+result.stderr)
        data = json.loads((output/'comparison.json').read_text())
        self.assertTrue(data['field_tolerances_passed'])
        self.assertFalse(data['reproduction_passed'])
        self.assertEqual(data['time_metadata']['status'],'absent')
        self.assertEqual((output/'solver-exit-code.txt').read_text().strip(),'0')
        self.assertIn('FAKE solver', (output/'solver.log').read_text())
    def test_fake_time_metadata_and_existing_output(self):
        result,output = self.run_bundle('time','time')
        self.assertEqual(result.returncode,0,result.stdout+result.stderr)
        self.assertTrue(json.loads((output/'comparison.json').read_text())['reproduction_passed'])
        before = (output/'comparison.json').read_bytes()
        second,_ = self.run_bundle('time','time')
        self.assertNotEqual(second.returncode,0)
        self.assertEqual(before,(output/'comparison.json').read_bytes())
    def test_manifest_extra_file_and_symlink_are_rejected(self):
        verify = self.bundle/'scripts/verify_svmultiphysics_pipe_inputs.py'
        manifest = self.bundle/'manifest.json'
        case = self.bundle/'case'
        def check():
            return subprocess.run([sys.executable,verify,manifest,case],capture_output=True,text=True)
        self.assertEqual(check().returncode,0)
        original = manifest.read_bytes()
        manifest.write_bytes(original+b' ')
        self.assertNotEqual(check().returncode,0)
        manifest.write_bytes(original)
        extra = case/'unexpected.txt'
        extra.write_text('unexpected')
        self.assertNotEqual(check().returncode,0)
        extra.unlink()
        target = case/'solver.xml'
        data = target.read_bytes()
        target.unlink()
        outside = self.root/'other.xml'
        outside.write_bytes(data)
        target.symlink_to(outside)
        self.assertNotEqual(check().returncode,0)

    def test_solver_failure_and_corrupt_input(self):
        result,output = self.run_bundle('failed','fail')
        self.assertEqual(result.returncode,33,result.stdout+result.stderr)
        self.assertEqual((output/'solver-exit-code.txt').read_text().strip(),'33')
        self.assertFalse((output/'comparison.json').exists())
        result,missing = self.run_bundle('missing','missing')
        self.assertEqual(result.returncode,3,result.stdout+result.stderr)
        self.assertFalse((missing/'comparison.json').exists())
        self.assertIn('result_005.vtu is missing',result.stderr)
        with (self.bundle/'case/solver.xml').open('ab') as f: f.write(b'x')
        result,output = self.run_bundle('corrupt','time')
        self.assertNotEqual(result.returncode,0)
        self.assertFalse(output.exists())

if __name__ == '__main__':
    unittest.main()
