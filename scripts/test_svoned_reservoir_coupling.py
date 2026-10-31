#!/usr/bin/env python3
import hashlib
from pathlib import Path
import sys
import unittest
from unittest.mock import patch
import svoned_rcr_transaction as native
import svoned_reservoir_coupling as coupling

WORKER,LIBRARY,FIXTURE=map(lambda x:Path(x).resolve(),sys.argv[1:4])
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()


def backend():return native.Transaction(WORKER,LIBRARY,FIXTURE,worker_sha256=sha(WORKER),library_sha256=sha(LIBRARY))


class CouplingFailureTests(unittest.TestCase):
    def test_native_failure_does_not_advance(self):
        with backend() as b:
            initial=b.state()
            with self.assertRaisesRegex(ValueError,'flow tolerance'):coupling.ReservoirCoupling(b,flow_tolerance=1e-9)
            self.assertEqual(b.state(),initial)
            system=coupling.ReservoirCoupling(b)
            with patch.object(b,'trial',side_effect=ArithmeticError('injected failure')):
                with self.assertRaises(ArithmeticError):system.advance(1.)
            self.assertEqual(b.state(),initial)
            with self.assertRaisesRegex(RuntimeError,'unavailable'):system.state()

    def test_lost_commit_acknowledgement_poisoned(self):
        with backend() as b:
            system=coupling.ReservoirCoupling(b)
            send=b._send;receive=b._receive;commit_sent=[False]
            def track(command):
                send(command)
                if command=='COMMIT':commit_sent[0]=True
            def fail_ack():
                if commit_sent[0]:raise RuntimeError('injected acknowledgement loss')
                return receive()
            with patch.object(b,'_send',side_effect=track),patch.object(b,'_receive',side_effect=fail_ack):
                with self.assertRaises(native.OutcomeUnknown):system.advance(0.)
            self.assertTrue(commit_sent[0])
            with self.assertRaisesRegex(RuntimeError,'unavailable'):system.state()
            with self.assertRaisesRegex(RuntimeError,'closed'):b.state()

if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
