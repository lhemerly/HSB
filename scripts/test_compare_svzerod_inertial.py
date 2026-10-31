#!/usr/bin/env python3
"""Guard the zero-compliance external control's topology and trace reader."""
import csv
import json
from pathlib import Path
import tempfile
import unittest

import compare_svzerod_inertial as comparison


class Guards(unittest.TestCase):
    def test_config_matches_declared_control(self):
        root = Path(__file__).resolve().parent.parent
        path = root/'crates/hemo-solver-0d/tests/fixtures/svzerod-two-chamber.json'
        c = comparison.config_from_fixture(json.loads(path.read_text()))
        self.assertEqual(c['vessels'][0]['zero_d_element_values'], {'R_poiseuille':.5,'C':0.,'L':.2})
        self.assertEqual(c['simulation_parameters']['rho_infty'], 0.)
        self.assertEqual([v['name'] for v in c['valves']], ['BA'])
        self.assertEqual(c['initial_condition']['flow:Jin:AB'], 0.)
        self.assertEqual(c['initial_condition']['Vc:A'], 1.2)
        self.assertEqual(c['initial_condition']['Vc:B'], 1.)
        self.assertEqual(len(c['junctions']), 2)

    def test_trace_alignment_and_nonfinite_guards(self):
        names = ['Vc:A','Vc:B','pressure:A:Jin','pressure:Jout:B','flow:Jin:AB','flow:B:BA',
                 'flow:A:Jin','flow:AB:Jout','flow:Jout:B','flow:BA:A']
        rows = [(name, float(i), 1.) for name in names for i in range(4)]
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp)/'external.csv'
            def write(data):
                with path.open('w',newline='') as f:
                    writer=csv.writer(f);writer.writerow(['name','time','y']);writer.writerows(data)
            write(rows)
            output, mismatch = comparison.read_external(path,1)
            self.assertEqual(len(output),4);self.assertEqual(mismatch,0.)
            invalid = rows.copy();invalid[0] = (names[0],0.,float('nan'));write(invalid)
            with self.assertRaises(ValueError): comparison.read_external(path,1)
            invalid = rows.copy();invalid.pop();write(invalid)
            with self.assertRaises(ValueError): comparison.read_external(path,1)
            invalid = rows.copy();invalid[1] = (names[0],.3,1.);write(invalid)
            with self.assertRaises(ValueError): comparison.read_external(path,1)
            invalid = rows.copy();invalid[-1] = (names[-1],3.,2.);write(invalid)
            self.assertEqual(comparison.read_external(path,1)[1],1.)


if __name__ == '__main__': unittest.main()
