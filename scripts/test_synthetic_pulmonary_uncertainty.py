#!/usr/bin/env python3
"""Check the declared fixed factor grid and independent reference implementation."""
import copy, json, unittest
from pathlib import Path
import make_synthetic_pulmonary_uncertainty as generator
import audit_synthetic_pulmonary_uncertainty as audit
import validate_synthetic_shunt as prior

class GridTests(unittest.TestCase):
 def test_exact_scenarios_and_preserved_nominal(self):
  source=json.loads(generator.SOURCE.read_text())
  nominal=next(s for s in source['scenarios'] if s['id']=='nominal')
  built=generator.build();refined=generator.build(True)
  expected={}
  for p_label,pvr in audit.FACTORS.items():
   for r_label,rv in audit.RV.items():
    item=copy.deepcopy(nominal);item['id']=p_label+'_'+r_label
    for field in ('forward_resistance_pa_s_per_m3','reverse_resistance_pa_s_per_m3'):
     item['connections'][5][field]*=pvr
    item['compartments'][4]['pressure_law']['maximum_elastance_pa_per_m3']*=rv
    expected[item['id']]=item
  self.assertEqual({s['id']:s for s in built['scenarios']},expected)
  self.assertEqual(built,json.loads(Path('examples/synthetic-circuit-pulmonary-uncertainty.json').read_text()))
  self.assertTrue(built['include_directional_transfers'])
  self.assertEqual(built['candidates'],source['candidates'])
  cfg=refined['plan']['integrator'];cfg.update({'maximum_step_s':.004,'relative_tolerance':1e-8,'absolute_tolerance_m3':1e-14})
  self.assertEqual(refined,built)
  self.assertEqual(built['plan']['integrator']['maximum_attempts'],1_000_000)
 def test_reference_nominal_and_shunt_branches(self):
  states=[[93.,835.,3000.,90.,176.,175.,550.,130.],[120.,850.,2900.,80.,150.,160.,500.,120.]]
  for t in (0.,.1,.6,398.444):
   for state in states:
    for candidate in audit.SHUNT:
     for actual,expected in zip(audit.rhs(t,state,1.,1.,candidate),prior.rhs(t,state,'nominal',candidate)):
      self.assertAlmostEqual(actual,expected,places=9)
 def test_reference_factor_effects_are_confined_to_expected_edges(self):
  state=[120.,850.,2900.,80.,150.,160.,500.,120.]; t=.1
  base=audit.rhs(t,state,1.,1.,'closed'); change=audit.rhs(t,state,10.,1.,'closed')
  for i in (0,1,2,3,4,7):self.assertEqual(base[i],change[i])
  self.assertNotEqual(base[5],change[5]);self.assertAlmostEqual(base[5]-change[5],-(base[6]-change[6]))
  self.assertNotEqual(audit.pressure(t,state,.5)[4],audit.pressure(t,state,1.5)[4])
  for candidate in audit.SHUNT:self.assertAlmostEqual(sum(audit.rhs(t,state,4.,1.5,candidate)),0.,places=9)

if __name__=='__main__':unittest.main()
