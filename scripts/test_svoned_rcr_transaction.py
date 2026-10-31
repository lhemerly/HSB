#!/usr/bin/env python3
import hashlib
import json
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import unittest
from unittest.mock import patch
import svoned_rcr_transaction as tx

WORKER=Path(sys.argv[1]).resolve();LIBRARY=Path(sys.argv[2]).resolve();FIXTURE=Path(sys.argv[3]).resolve();ONE=Path(sys.argv[4]).resolve();REFERENCE=Path(sys.argv[5]).resolve()
WHASH=hashlib.sha256(WORKER.read_bytes()).hexdigest();LHASH=hashlib.sha256(LIBRARY.read_bytes()).hexdigest()


def backend(worker=WORKER,whash=WHASH,fixture=FIXTURE):
    return tx.Transaction(worker,LIBRARY,fixture,worker_sha256=whash,library_sha256=LHASH)


def reference():
    return [json.loads(line.split('SVONED_REPLAY ',1)[1]) for line in REFERENCE.read_text().splitlines() if 'SVONED_REPLAY ' in line]


class TransactionTests(unittest.TestCase):
    def test_real_reject_commit_and_baseline(self):
        refs=reference();self.assertEqual(len(refs),4)
        with backend() as b,backend() as other:
            for i,flow in enumerate((10.,20.,10.,0.)):
                before=b.state()
                intended=b.trial(flow)
                self.assertEqual(b.state(),before)
                with self.assertRaises(ValueError):b.trial(flow)
                with self.assertRaises(ValueError):other.commit(intended)
                b.reject(intended);self.assertEqual(b.state(),before)
                with self.assertRaises(ValueError):b.commit(intended)
                altered=b.trial(flow+5.);b.reject(altered);self.assertEqual(b.state(),before)
                actual=b.trial(flow)
                self.assertEqual(actual.vector,tuple(refs[i]['solution']))
                self.assertEqual(actual.pressure_dyn_cm2,refs[i]['boundary'])
                b.commit(actual)
                self.assertEqual(b.state(),(actual.time_seconds,actual.flow_cm3_s,actual.pressure_dyn_cm2,actual.vector))
            print('TRANSACTION_RESULT '+json.dumps({'windows':4,'exact_fresh_baseline':True,
                  'rejects_per_window':2,'last_boundary':actual.pressure_dyn_cm2,'last_vector':actual.vector},allow_nan=False))

    def test_known_native_failure_rolls_back(self):
        with tempfile.TemporaryDirectory() as tmp:
            proc=subprocess.run([str(WORKER),str(LIBRARY),str(ONE)],cwd=tmp,
                input=b'STATE\nTRY 10\nSTATE\nTRY 0\nSTATE\n',stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=15,check=True)
        lines=proc.stdout.decode().splitlines();self.assertEqual([x.split()[0] for x in lines],['READY','STATE','FAIL','STATE','TRIAL','STATE'])
        self.assertEqual(tx.Transaction._parse(lines[1],'STATE'),tx.Transaction._parse(lines[3],'STATE'))
        self.assertEqual(tx.Transaction._parse(lines[1],'STATE'),tx.Transaction._parse(lines[5],'STATE'))
        self.assertIn(b'Newton not converged',proc.stderr)
        with self.assertRaisesRegex(ValueError,'unsupported fixture'):backend(fixture=ONE)
        with tempfile.TemporaryDirectory() as tmp:
            oversized=subprocess.run([str(WORKER),str(LIBRARY),str(FIXTURE)],cwd=tmp,
                input=b'X'*200+b'\n',stdout=subprocess.PIPE,stderr=subprocess.PIPE,timeout=15)
        self.assertNotEqual(oversized.returncode,0)

    def test_input_and_protocol_failures(self):
        with backend() as b:
            old=b.state()
            with self.assertRaises(AttributeError):b.window_seconds=0.001
            for val in (True,101.,-101.,float('inf'),float('nan')):
                with self.assertRaises(ValueError):b.trial(val)
            self.assertEqual(b.state(),old)
            with patch.object(b,'_commits',512):
                with self.assertRaisesRegex(ValueError,'window limit'):b.trial(1.)
                self.assertEqual(b.state(),old)
        for line in ('','STATE 1 2','STATE '+'0 '*105,'STATE '+'nan '*105):
            with self.assertRaises(RuntimeError):tx.Transaction._parse(line,'STATE')
        with tempfile.TemporaryDirectory() as d:
            worker=Path(d)/'worker';shutil.copyfile(WORKER,worker);worker.chmod(0o700)
            worker.write_bytes(worker.read_bytes()+b'x')
            with self.assertRaisesRegex(ValueError,'artifact hash'):backend(worker=worker)
        with self.assertRaisesRegex(ValueError,'artifact hash'):
            tx.Transaction(WORKER,LIBRARY,FIXTURE,worker_sha256=WHASH,library_sha256='0'*64)
        for dt in (0.003,True,float('nan')):
            with self.assertRaisesRegex(ValueError,'window size'):
                tx.Transaction(WORKER,LIBRARY,FIXTURE,worker_sha256=WHASH,library_sha256=LHASH,window_seconds=dt)
        with backend() as b:
            with patch.object(b,'_receive',side_effect=RuntimeError('worker timeout')):
                with self.assertRaisesRegex(RuntimeError,'timeout'):b.trial(10.)
            with self.assertRaisesRegex(RuntimeError,'closed'):b.state()

    def test_commit_ack_loss_and_worker_death_are_unknown(self):
        with backend() as b:
            t=b.trial(10.)
            with patch.object(b,'_receive',side_effect=RuntimeError('lost acknowledgement')):
                with self.assertRaises(tx.OutcomeUnknown):b.commit(t)
            with self.assertRaisesRegex(RuntimeError,'closed'):b.state()
        with backend() as b:
            t=b.trial(10.);b._child.kill();b._child.wait(timeout=2)
            with self.assertRaises(tx.OutcomeUnknown):b.commit(t)
            with self.assertRaisesRegex(RuntimeError,'closed'):b.state()

if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
