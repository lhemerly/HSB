#!/usr/bin/env python3
"""Guard reconstructed default-stage and endpoint residual calculations."""
import unittest
import diagnose_svzerod_four_chamber_default_stages as d


class StageGuards(unittest.TestCase):
    def test_stage_and_endpoint_residuals(self):
        chambers=[{'name':n,'type':'LinearElastanceChamber','values':{'Epass':1.,'Emax':0.,'Vrest':.5},
                   'activation_function':{'type':'piecewise_cosine','contract_start':.1,'contract_duration':.2,
                                          'relax_start':.3,'relax_duration':.2}} for n in d.CHAMBER_PRESSURES]
        valves=[{'name':n,'params':{'Rmin':1.,'Rmax':2.}} for n in d.VALVE_FIELDS]
        case={'simulation_parameters':{'cardiac_period':1.},'chambers':chambers,'valves':valves}
        keys=set(d.CHAMBER_PRESSURES.values())|{'Vc:'+n for n in d.CHAMBER_PRESSURES}
        for fields in d.VALVE_FIELDS.values():keys.update(fields)
        keys.update('extra:'+str(i) for i in range(48-len(keys)))
        groups={key:[(0.,0.),(1.,0.)] for key in keys}
        for key in d.CHAMBER_PRESSURES.values():groups[key]=[(0.,1.),(1.,1.)]
        for _,down,_ in d.VALVE_FIELDS.values():groups[down]=[(0.,1.),(1.,1.)]
        for name in d.CHAMBER_PRESSURES:groups['Vc:'+name]=[(0.,1.5),(1.,1.5)]
        r=d.stage_report(groups,case,1)
        self.assertTrue(all(v['maximum_stage_residual']==0 for v in r['chambers'].values()))
        self.assertTrue(all(v['maximum_endpoint_residual']==0 for v in r['valves'].values()))
        flow=d.VALVE_FIELDS['tricuspid'][2];groups[flow]=[(0.,0.),(1.,1.)]
        r=d.stage_report(groups,case,1)
        self.assertEqual(r['valves']['tricuspid']['maximum_endpoint_residual'],2.)
        self.assertAlmostEqual(r['valves']['tricuspid']['maximum_stage_residual'],4/3)


if __name__=='__main__':unittest.main()
