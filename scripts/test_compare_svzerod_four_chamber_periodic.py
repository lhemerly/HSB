#!/usr/bin/env python3
"""Guard the periodic-cycle alignment and reported endpoint indicator."""
import csv
from pathlib import Path
import tempfile
import unittest

import compare_svzerod_four_chamber_periodic as comparison
from test_compare_svzerod_four_chamber_matched import synthetic
from compare_svzerod_four_chamber_matched import fields


class PeriodicGuards(unittest.TestCase):
    def test_endpoint_indicator_uses_peak_scale(self):
        values=[{'pressure':1.,'flow':0.},{'pressure':4.,'flow':-2.},{'pressure':2.,'flow':1.}]
        result=comparison.cycle_indicator(values)
        self.assertEqual(result['pressure'],.25)
        self.assertEqual(result['flow'],.5)
        with self.assertRaises(ValueError):comparison.cycle_indicator(values[:1])

    def test_external_last_cycle_time_grid(self):
        model,v,q=synthetic();row=fields(model,0.,v,q)
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'external.csv'
            with path.open('w',newline='') as stream:
                writer=csv.writer(stream);writer.writerow(('name','time','y'))
                for name,value in row.items():
                    for t in (0.,.5,1.):writer.writerow((name,t,value))
            self.assertEqual(len(comparison.external_rows(path,model,2)),3)
            data=path.read_text().replace(',0.5,',',0.4,',1);path.write_text(data)
            with self.assertRaises(ValueError):comparison.external_rows(path,model,2)


if __name__=='__main__':unittest.main()
