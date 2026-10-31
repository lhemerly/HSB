#!/usr/bin/env python3
import copy
from decimal import Decimal
import json
from pathlib import Path
import sys
import tempfile
import unittest
import audit_svoned_reservoir_coupling as coupling
import audit_svoned_reservoir_replay as replay
import audit_svoned_pressure_precision as precision

COUPLED,FAILURE,REPLAY,PRESSURE=map(Path,sys.argv[1:5])

class AuditTests(unittest.TestCase):
    def test_coupled_and_incomplete(self):
        w,f,s,c=coupling.read(COUPLED);good=coupling.audit(w,f,s,c)
        self.assertEqual(good['status'],'complete');self.assertTrue(all(good['checks'].values()))
        missing=coupling.audit(w[:-1],[],[],c)
        self.assertEqual(missing['status'],'incomplete');self.assertFalse(missing['checks']['inlet_integral'])
        failed=coupling.audit(*coupling.read(FAILURE))
        self.assertEqual(failed['accepted_windows'],0);self.assertTrue(all(v is None for v in failed['checks'].values()))
        altered=copy.deepcopy(w);altered[0]['input1']+=Decimal('1')
        broken=coupling.audit(altered,f,s,c)
        self.assertFalse(broken['checks']['waveform']);self.assertFalse(broken['checks']['reservoir_balance'])
        with self.assertRaises(ValueError):coupling.audit([],[],[],[{'fixture_sha256':'wrong'}])

    def test_precision_and_replay_mutations(self):
        self.assertTrue(all(precision.audit(PRESSURE)['checks'].values()))
        self.assertTrue(replay.audit(COUPLED,REPLAY)['exact'])
        with tempfile.TemporaryDirectory() as tmp:
            p=Path(tmp)/'precision.log';lines=PRESSURE.read_text().splitlines()
            i=next(i for i,l in enumerate(lines) if 'PRESSURE_AREA ' in l and '"area":1,' in l)
            row=json.loads(lines[i].split('PRESSURE_AREA ',1)[1]);row['stable']+=1.
            lines[i]='PRESSURE_AREA '+json.dumps(row);p.write_text('\n'.join(lines))
            self.assertFalse(precision.audit(p)['checks']['near_absolute'])
            p.write_text('\n'.join(lines[:-1]))
            with self.assertRaises(ValueError):precision.audit(p)
            q=Path(tmp)/'replay.log';lines=REPLAY.read_text().splitlines()
            i=next(i for i,l in enumerate(lines) if 'SVONED_REPLAY ' in l)
            row=json.loads(lines[i].split('SVONED_REPLAY ',1)[1]);row['boundary']+=1.
            lines[i]='SVONED_REPLAY '+json.dumps(row);q.write_text('\n'.join(lines))
            self.assertFalse(replay.audit(COUPLED,q)['exact'])
            q.write_text('\n'.join(lines)+'\nError: Newton not converged\n')
            with self.assertRaises(ValueError):replay.audit(COUPLED,q)

if __name__=='__main__':unittest.main(argv=[sys.argv[0]],verbosity=2)
