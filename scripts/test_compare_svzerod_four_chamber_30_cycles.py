#!/usr/bin/env python3
"""Guard full-trajectory shape, timing and archived-reference checks."""
import csv
from pathlib import Path
import tempfile
import unittest
from unittest.mock import patch

import compare_svzerod_four_chamber_30_cycles as comparison
from compare_svzerod_four_chamber_matched import fields
from test_compare_svzerod_four_chamber_matched import synthetic


class TrajectoryGuards(unittest.TestCase):
    def test_reference_error_requires_aligned_fields(self):
        model,v,q=synthetic();a=fields(model,0.,v,q);b=dict(a)
        self.assertEqual(comparison.reference_error([a],[b]),0.)
        b['Vc:right_atrium']+=1.
        self.assertGreater(comparison.reference_error([a],[b]),0.)
        del b['Vc:right_atrium']
        with self.assertRaises(ValueError):comparison.reference_error([a],[b])

    def test_full_trajectory_rejects_wrong_times_and_nonfinite(self):
        model,v,q=synthetic();f=fields(model,0.,v,q)
        with tempfile.TemporaryDirectory() as tmp,patch.object(comparison,'CYCLES',2),patch.object(comparison,'INTERVALS',2):
            path=Path(tmp)/'external.csv'
            with path.open('w',newline='') as stream:
                writer=csv.writer(stream);writer.writerow(('name','time','y'))
                for name,value in f.items():
                    for i in range(5):writer.writerow((name,i*.5,value))
            self.assertEqual(len(comparison.read_external_full(path,model)),5)
            data=path.read_text().replace(',0.5,',',0.4,',1);path.write_text(data)
            with self.assertRaises(ValueError):comparison.read_external_full(path,model)


if __name__=='__main__':unittest.main()
