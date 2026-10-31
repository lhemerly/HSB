#!/usr/bin/env python3
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
import audit_svoned_rcr_checkpoint as audit

DIRECTORY=Path(sys.argv[1])

class CheckpointAuditTests(unittest.TestCase):
    def test_observed_checks_and_mutations(self):
        r=audit.audit(DIRECTORY)
        self.assertTrue(all(r['checks'].values()))
        self.assertTrue(all(v['passes'] for v in r['comparisons'].values()))
        with tempfile.TemporaryDirectory() as temp:
            d=Path(temp)
            for name in ('patched-baseline','patched-trials','patched-resistance','original-fresh-rcr','original-fresh-resistance','patched-nonconverge'):
                p=DIRECTORY/f'svoned-checkpoint-{name}-v1.log';shutil.copyfile(p,d/p.name)
            p=d/'svoned-checkpoint-patched-trials-v1.log';original=p.read_text();lines=original.splitlines()
            i=next(i for i,l in enumerate(lines) if 'SVONED_CHECKPOINT ' in l)
            row=json.loads(lines[i].split('SVONED_CHECKPOINT ',1)[1]);row['solution'][0]+=0.01
            lines[i]='SVONED_CHECKPOINT '+json.dumps(row);p.write_text('\n'.join(lines))
            self.assertFalse(audit.audit(d)['comparisons']['rcr_rejected_trials_vs_fresh']['passes'])
            p.write_text(original+'\nNewton not converged\n')
            with self.assertRaises(ValueError):audit.audit(d)
            p.write_text(original);p.unlink()
            with self.assertRaises(FileNotFoundError):audit.audit(d)

if __name__=='__main__':unittest.main(argv=[sys.argv[0]])
