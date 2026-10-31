#!/usr/bin/env python3
"""Mutation tests for the synthetic svOneD pulse auditor using local run artifacts."""
import importlib.util
import json
import re
import shutil
import sys
import tempfile
import unittest
from pathlib import Path

if len(sys.argv) != 3:
    raise SystemExit('usage: test_audit_svoned_pulse.py PASSING_NATIVE_DIR PASSING_HEART_JSON')
NATIVE, HEART = map(Path, sys.argv[1:])
spec = importlib.util.spec_from_file_location('pulse_audit', Path(__file__).with_name('audit_svoned_pulse.py'))
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)

class PulseAuditTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.addCleanup(self.tmp.cleanup)
        self.d = Path(self.tmp.name)
        for name in ('oned.log', 'results_pulse_seg0_pressure.dat', 'results_pulse_seg0_flow.dat', 'results_pulse_seg0_area.dat'):
            shutil.copyfile(NATIVE/name,self.d/name)
        self.heart = self.d/'heart.json'
        shutil.copyfile(HEART,self.heart)
    def audit(self):
        return module.audit(self.d,self.heart,200,1600)
    def test_accepted_control_and_dimensions(self):
        self.assertTrue(all(self.audit()['checks'].values()))
        with self.assertRaises(ValueError):
            module.audit(self.d,self.heart,100,1600)
    def test_native_nan_or_bad_time(self):
        p=self.d/'oned.log'; original=p.read_text()
        p.write_text(original+'Calculated a NaN for the residual.\nTerminated.\n')
        self.assertFalse(self.audit()['checks']['native_solver'])
        p.write_text(re.sub(r'(^\s*Time = )[^,]+',r'\g<1>0.05',original,count=1,flags=re.MULTILINE))
        self.assertFalse(self.audit()['checks']['native_solver'])
    def test_negative_balance_and_bad_pressure(self):
        data=json.loads(self.heart.read_text());data['sum_absolute_volume_balance_m3']=-1e-20;self.heart.write_text(json.dumps(data))
        self.assertFalse(self.audit()['checks']['heart_balance'])
        shutil.copyfile(HEART,self.heart)
        p=self.d/'results_pulse_seg0_pressure.dat';rows=[r.split() for r in p.read_text().splitlines()];rows[1][10]='100000';p.write_text('\n'.join(' '.join(row) for row in rows)+'\n')
        self.assertFalse(self.audit()['checks']['pressure_profile'])
    def test_wrong_inlet_or_missing_profile(self):
        p=self.d/'results_pulse_seg0_flow.dat';rows=[r.split() for r in p.read_text().splitlines()];rows[0][10]='9';p.write_text('\n'.join(' '.join(row) for row in rows)+'\n')
        self.assertFalse(self.audit()['checks']['native_inlet'])
        (self.d/'results_pulse_seg0_area.dat').unlink()
        with self.assertRaises(FileNotFoundError):
            self.audit()

if __name__ == '__main__':
    unittest.main(argv=[sys.argv[0]], verbosity=2)
