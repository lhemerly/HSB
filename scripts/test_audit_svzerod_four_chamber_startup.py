#!/usr/bin/env python3
"""Test startup-state grid and equation residual guards."""
import csv
from pathlib import Path
import tempfile
import unittest

import audit_svzerod_four_chamber_startup as audit


class Guards(unittest.TestCase):
    def test_residuals_detect_chamber_and_valve_mismatch(self):
        case={'chambers':[{'name':n,'activation_function':{'type':'piecewise_cosine','contract_start':.1},
                           'values':{'Epass':2.,'Vrest':1.}} for n in audit.PRESSURES],
              'valves':[{'name':n,'params':{'Rmin':2.,'Rmax':4.}} for n in audit.VALVES]}
        values={}
        for n,key in audit.PRESSURES.items():values['Vc:'+n]=2.;values[key]=2.
        for name,(up,down) in audit.VALVES.items():values[down]=1.;values[f'flow:{up}:{name}']=.5
        chambers,valves=audit.residuals(case,values)
        self.assertTrue(all(x['reported_minus_law']==0 for x in chambers.values()))
        self.assertTrue(all(x['pressure_minus_resistive_drop']==0 for x in valves.values()))
        values[audit.PRESSURES['right_atrium']]=3.
        chambers,valves=audit.residuals(case,values)
        self.assertEqual(chambers['right_atrium']['reported_minus_law'],1.)
        self.assertEqual(valves['tricuspid']['pressure_minus_resistive_drop'],1.)

    def test_complete_time_grid_and_nonfinite_rejected(self):
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'output.csv'
            with path.open('w',newline='') as f:
                writer=csv.writer(f);writer.writerow(('name','time','y'))
                for name in range(48):
                    for i in range(689):writer.writerow((str(name),i/688,1.))
            self.assertEqual(len(audit.first_states(path,1,1.)),48)
            data=path.read_text().replace(',1.0\n',',nan\n',1);path.write_text(data)
            with self.assertRaises(ValueError):audit.first_states(path,1,1.)


if __name__=='__main__':unittest.main()
