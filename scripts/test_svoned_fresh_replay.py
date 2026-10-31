#!/usr/bin/env python3
import hashlib
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
from unittest.mock import patch
import svoned_fresh_replay as replay

WORKER=Path(sys.argv[1]).resolve();LIBRARY=Path(sys.argv[2]).resolve();FIXTURE=Path(sys.argv[3]).resolve();BASELINE=Path(sys.argv[4]).resolve()
WHASH=hashlib.sha256(WORKER.read_bytes()).hexdigest();LHASH=hashlib.sha256(LIBRARY.read_bytes()).hexdigest()


def backend(worker=WORKER,worker_hash=WHASH):
    return replay.FreshReplay(worker,LIBRARY,FIXTURE,worker_sha256=worker_hash,library_sha256=LHASH)


def reference():
    for line in BASELINE.read_text().splitlines():
        if 'SVONED_PROBE ' in line:return json.loads(line.split('SVONED_PROBE ',1)[1])
    raise ValueError('missing baseline')


class FreshReplayTests(unittest.TestCase):
    def test_actual_trials_commit_reject_and_identity(self):
        r=backend();other=backend()
        first=r.trial(10);self.assertEqual(r.committed_flows,())
        self.assertEqual(first.result[2],tuple(reference()['saved']))
        with self.assertRaises(ValueError):other.commit(first)
        r.commit(first);self.assertEqual(r.committed_flows,(10.,))
        with self.assertRaises(ValueError):r.commit(first)
        bad=r.trial(90);r.reject(bad);self.assertEqual(r.committed_flows,(10.,))
        with self.assertRaises(ValueError):r.commit(bad)
        same=r.trial(20);r.reject(same)
        accepted=r.trial(20);repeated=r.trial(20)
        self.assertEqual(accepted.result,repeated.result)
        ref=reference()
        self.assertEqual(accepted.result[1],ref['boundary'])
        self.assertEqual(accepted.result[2],tuple(ref['solution']))
        r.commit(accepted);self.assertEqual(r.committed_flows,(10.,20.))
        with self.assertRaises(ValueError):r.commit(repeated)
        print('REPLAY_RESULT '+json.dumps({'matched_previous_baseline_exactly':True,
              'rejected_perturbation':True,'repeated_trial_exactly':True,'committed_flows':r.committed_flows,
              'boundary':accepted.result[1],'solution':accepted.result[2]},allow_nan=False))

    def test_limits_hashes_and_replay_drift(self):
        r=backend()
        for flow in (float('nan'),float('inf'),101.,-101.,True):
            with self.assertRaises(ValueError):r.trial(flow)
        r.commit(r.trial(10))
        original=replay.parse_log
        def corrupt(*args):
            rows=original(*args);t,b,v=rows[0];rows[0]=(t,b+1.,v);return rows
        with patch.object(replay,'parse_log',side_effect=corrupt):
            with self.assertRaisesRegex(RuntimeError,'replay diverged'):r.trial(20)
        self.assertEqual(r.committed_flows,(10.,))
        with tempfile.TemporaryDirectory() as tmp:
            worker=Path(tmp)/'worker';shutil.copyfile(WORKER,worker);worker.chmod(0o700)
            check=backend(worker,WHASH);worker.write_bytes(worker.read_bytes()+b'x')
            with self.assertRaisesRegex(ValueError,'worker hash changed'):check.trial(10)
            fixture=Path(tmp)/'bad.in';fixture.write_bytes(b'invalid')
            with self.assertRaisesRegex(ValueError,'unsupported fixture'):
                replay.FreshReplay(WORKER,LIBRARY,fixture,worker_sha256=WHASH,library_sha256=LHASH)

    def test_longer_replay_and_failed_process_preserves_commits(self):
        r=backend()
        for flow in (10.,20.,10.,0.):
            t=r.trial(flow);r.commit(t)
        self.assertEqual(r.committed_flows,(10.,20.,10.,0.))
        with patch.object(replay.subprocess,'run',side_effect=replay.subprocess.TimeoutExpired('worker',1)):
            with self.assertRaisesRegex(RuntimeError,'timed out'):r.trial(10.)
        self.assertEqual(r.committed_flows,(10.,20.,10.,0.))
        failed=replay.subprocess.CompletedProcess(args=['worker'],returncode=1)
        with patch.object(replay.subprocess,'run',return_value=failed):
            with self.assertRaisesRegex(RuntimeError,'process failed'):r.trial(10.)
        self.assertEqual(r.committed_flows,(10.,20.,10.,0.))
        t=r.trial(10.);r.reject(t)
        self.assertEqual(r.committed_flows,(10.,20.,10.,0.))

    def test_parse_rejects_nonconvergence_and_corruption(self):
        valid={'index':0,'time':0.002,'boundary':1.,'solution':[1.,10.]+[1.,1.]*50}
        row='SVONED_REPLAY '+json.dumps(valid)+'\n'
        self.assertEqual(len(replay.parse_log(row.encode(),1,[10.])),1)
        for content in ('Error: Newton not converged\n'+row,'',row+row):
            with self.assertRaises(RuntimeError):replay.parse_log(content.encode(),1,[10.])
        valid['solution'][4]=float('nan')
        with self.assertRaises(RuntimeError):replay.parse_log(('SVONED_REPLAY '+json.dumps(valid)).encode(),1,[10.])
        valid['solution'][4]=0.
        with self.assertRaisesRegex(RuntimeError,'nonpositive area'):replay.parse_log(('SVONED_REPLAY '+json.dumps(valid)).encode(),1,[10.])

if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
