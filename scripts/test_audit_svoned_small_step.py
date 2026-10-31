#!/usr/bin/env python3
"""Mutation checks for retained svOneD small-step and balance audits."""
import json
import re
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
import audit_svoned_pulse
import audit_svoned_small_step_balance

if len(sys.argv)!=4:
    raise SystemExit('usage: test_audit_svoned_small_step.py INPUT_DIR RUN_DIR HEART_JSON')
INPUTS,RUN,HEART=(Path(x).resolve() for x in sys.argv[1:])
AUDITOR=Path(__file__).with_name('audit_svoned_small_step_controls.py').resolve()

class SmallStepAuditTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.addCleanup(self.tmp.cleanup)
        self.root=Path(self.tmp.name);self.inputs=self.root/'inputs';self.run=self.root/'run'
        shutil.copytree(INPUTS,self.inputs);shutil.copytree(RUN,self.run)
        self.heart=self.root/'heart.json';shutil.copyfile(HEART,self.heart)
    def run_control_audit(self):
        return subprocess.run([sys.executable,str(AUDITOR),str(self.inputs),str(self.run),str(self.root/'out.json')],capture_output=True,text=True)
    def test_control_baseline_and_missing_case(self):
        self.assertEqual(self.run_control_audit().returncode,0)
        report=json.loads((self.root/'out.json').read_text());self.assertEqual(sum(c['corrected_completed'] for c in report['cases']),4)
        (self.root/'out.json').unlink()
        p=self.inputs/'manifest.json';items=json.loads(p.read_text());items.pop();p.write_text(json.dumps(items))
        self.assertNotEqual(self.run_control_audit().returncode,0)
    def test_hash_guard(self):
        p=self.run/'no_stabilization-6400'/'results_pulse_seg0_area.dat';p.write_bytes(p.read_bytes()+b' ')
        self.assertNotEqual(self.run_control_audit().returncode,0)
    def test_printed_times_and_bad_time(self):
        d=self.run/'no_stabilization-6400';self.assertTrue(audit_svoned_pulse.audit(d,self.heart,200,6400)['checks']['native_solver'])
        log=d/'oned.log';text=log.read_text();text=re.sub(r'(^\s*Time = )[^,]+',r'\g<1>0.05',text,count=1,flags=re.MULTILINE);log.write_text(text)
        self.assertFalse(audit_svoned_pulse.audit(d,self.heart,200,6400)['checks']['native_solver'])
    def test_balance_detects_volume_spike(self):
        d=self.run/'no_stabilization-6400';self.assertTrue(all(audit_svoned_small_step_balance.balance(d,self.heart,6400)['checks'].values()))
        area=d/'results_pulse_seg0_area.dat';rows=[line.split() for line in area.read_text().splitlines()]
        for row in rows: row[10]=str(float(row[10])+0.01)
        area.write_text('\n'.join(' '.join(row) for row in rows)+'\n')
        self.assertFalse(audit_svoned_small_step_balance.balance(d,self.heart,6400)['checks']['window'])
    def test_frozen_inlet_is_rejected(self):
        d=self.run/'no_stabilization-6400'
        p=d/'results_pulse_seg0_flow.dat'; rows=[line.split() for line in p.read_text().splitlines()]
        rows[0]=['0']*21
        p.write_text('\n'.join(' '.join(row) for row in rows)+'\n')
        self.assertFalse(audit_svoned_pulse.audit(d,self.heart,200,6400)['checks']['native_inlet'])
    def test_temporal_gate_retains_known_failure(self):
        script=Path(__file__).with_name('compare_svoned_small_step_temporal.py')
        output=self.root/'temporal.json'
        r=subprocess.run([sys.executable,str(script),str(self.run/'no_stabilization-3200'),str(self.run/'no_stabilization-6400'),str(self.heart),str(output)],capture_output=True,text=True)
        self.assertEqual(r.returncode,1)
        self.assertFalse(json.loads(output.read_text())['checks']['pressure_difference_below_0_1_pa'])

if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
