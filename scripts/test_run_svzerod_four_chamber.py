#!/usr/bin/env python3
"""Controlled acceptance and corruption checks for the four-chamber audit."""
import csv
import tempfile
import unittest
from pathlib import Path

import run_svzerod_four_chamber as audit


def fixture():
    names = [name for pair in audit.VALVES for name in pair]
    names += [f'extra:{i}' for i in range(48 - len(names))]
    coarse = {name: [(0., 1.), (.5, 1.), (1., 1.)] for name in names}
    fine = {name: [(0., 1.), (.25, 1.), (.5, 1.), (.75, 1.), (1., 1.)] for name in names}
    ordered = [(name, t, v) for name in names for t, v in coarse[name]]
    reference = {key: {str(i): row[j] for i, row in enumerate(ordered)}
                 for j, key in enumerate(('name', 'time', 'y'))}
    return coarse, fine, ordered, reference


class AuditGuards(unittest.TestCase):
    def test_reference_and_refinement_corruptions(self):
        c, f, rows, ref = fixture()
        self.assertTrue(all(audit.evaluate(c, f, rows, ref)['checks'].values()))
        ref['y']['0'] += 1.
        self.assertFalse(audit.evaluate(c, f, rows, ref)['checks']['published_reference_names_times_and_values'])
        ref['y']['0'] -= 1.
        f['extra:0'][2] = (.5, 2.)
        self.assertFalse(audit.evaluate(c, f, rows, ref)['checks']['all_time_refinement_scaled_differences_le_0_02'])
        f['extra:0'][2] = (.5, 1.)
        f['extra:0'][1] = (.3, 1.)
        self.assertFalse(audit.evaluate(c, f, rows, ref)['checks']['matching_refinement_times'])
        f['extra:0'][1] = (.25, 1.)
        f['extra:0'][-1] = (1., 2.)
        self.assertFalse(audit.evaluate(c, f, rows, ref)['checks']['all_final_cycle_endpoint_scaled_differences_le_0_02'])

    def test_valve_flow_mismatch(self):
        c, f, rows, ref = fixture()
        f[audit.VALVES[0][0]][1] = (.25, 1.1)
        self.assertFalse(audit.evaluate(c, f, rows, ref)['checks']['valve_flow_continuity'])

    def test_csv_rejects_nonfinite(self):
        c, _, rows, _ = fixture()
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / 'input.csv'
            with path.open('w', newline='') as stream:
                writer = csv.writer(stream); writer.writerow(('name', 'time', 'y')); writer.writerows(rows)
            self.assertEqual(len(audit.read_csv(path, 3)[0]), len(c))
            text = path.read_text().replace(',1.0\n', ',nan\n', 1)
            path.write_text(text)
            with self.assertRaises(ValueError):
                audit.read_csv(path, 3)


if __name__ == '__main__':
    unittest.main()
