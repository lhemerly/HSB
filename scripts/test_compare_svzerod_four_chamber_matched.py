#!/usr/bin/env python3
"""Guard full-case algebraic mapping and comparison failure detection."""
import csv
from pathlib import Path
import tempfile
import unittest

import compare_svzerod_four_chamber_matched as m


def synthetic():
    model={'period':1.,'chambers':[(1.,2.,.5,.1,.2,.3)]*4,
           'vessels':[(1.,2.,.1)]*6,'valves':[(1.,10.)]*4}
    volumes=[2.,1.5,2.3,2.1,3.,4.,5.,6.,7.,8.]
    flows=[.1,.2,.3,.4,.5,.6]
    return model,volumes,flows


class Guards(unittest.TestCase):
    def test_mapping_balances_branches_and_recovers_capacitors(self):
        model,v,q=synthetic();f=m.fields(model,0.,v,q)
        self.assertEqual(len(f),48)
        self.assertAlmostEqual(f['flow:pul_artery:J0'],f['flow:J0:Rpul_artery']+f['flow:J0:Lpul_artery'])
        self.assertAlmostEqual(f['flow:J3:left_atrium'],q[4]+q[5])
        startup={key:0. for key in f}
        startup.update({name:f[name] for name in f})
        restored_v,restored_q=m.initial_state(model,startup)
        for actual,expected in zip(restored_v,v):self.assertAlmostEqual(actual,expected)
        for actual,expected in zip(restored_q,q):self.assertAlmostEqual(actual,expected)
        c=m.conservation([f],model)
        self.assertAlmostEqual(c['initial_total_volume'],sum(v))
        self.assertLess(c['flow_balance_normalized'],1e-14)
        altered=dict(f);altered['flow:J0:Rpul_artery']+=2.
        self.assertGreater(m.conservation([altered],model)['flow_balance_normalized'],.1)

    def test_comparator_and_external_grid_reject_bad_data(self):
        model,v,q=synthetic();f=m.fields(model,0.,v,q);other=dict(f)
        self.assertTrue(all(x['max_normalized']==0 for x in m.compare([f],[other]).values()))
        other['Vc:right_atrium']+=1.
        self.assertGreater(m.compare([f],[other])['Vc:right_atrium']['max_normalized'],0.)
        other['Vc:right_atrium']=float('nan')
        with self.assertRaises(ValueError):m.compare([f],[other])
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'external.csv'
            with path.open('w',newline='') as stream:
                writer=csv.writer(stream);writer.writerow(('name','time','y'))
                for name,value in f.items():
                    for i in range(4):writer.writerow((name,float(i),value))
            self.assertEqual(len(m.read_external(path,model,1,f.keys())),4)
            text=path.read_text().replace(',0.0,',',0.25,',1);path.write_text(text)
            with self.assertRaises(ValueError):m.read_external(path,model,1,f.keys())

    def test_published_topology_checks_reject_changed_connections(self):
        ids={'pul_artery':1,'Rpul_artery':2,'Lpul_artery':3,'sys_artery':5,'pul_vein1':6,'sys_vein':7,'pul_vein2':8}
        chambers=[{'name':n,'type':'LinearElastanceChamber','values':{'Epass':1.,'Emax':1.,'Vrest':.5},
                   'activation_function':{'type':'piecewise_cosine','contract_start':.1,'contract_duration':.2,'relax_start':.3,'relax_duration':.3}}
                  for n in m.CHAMBERS]
        vessels=[{'vessel_name':n,'vessel_id':i,'zero_d_element_type':'BloodVessel',
                  'zero_d_element_values':{'C':0.,'L':0.,'R_poiseuille':0.} if n=='pul_artery' else {'C':1.,'L':1.,'R_poiseuille':1.}}
                 for n,i in ids.items()]
        endpoints={'tricuspid':('right_atrium','right_ventricle'),'mitral':('left_atrium','left_ventricle'),
                   'aortic':('left_ventricle','sys_artery'),'pulmonary':('right_ventricle','pul_artery')}
        valves=[{'name':n,'type':'PiecewiseValve','params':{'Rmin':1.,'Rmax':2.,'upstream_block':a,'downstream_block':b}}
                for n,(a,b) in endpoints.items()]
        defs=[('J0','inlet_vessels',[1],'outlet_vessels',[2,3]),('J0a','inlet_vessels',[2],'outlet_vessels',[6]),
              ('J0b','inlet_vessels',[3],'outlet_vessels',[8]),('J1','inlet_blocks',['sys_vein'],'outlet_blocks',['right_atrium']),
              ('J2','inlet_vessels',[5],'outlet_vessels',[7]),('J3','inlet_blocks',['pul_vein1','pul_vein2'],'outlet_blocks',['left_atrium'])]
        junctions=[{'junction_name':n,'junction_type':'NORMAL_JUNCTION',a:x,b:y} for n,a,x,b,y in defs]
        case={'simulation_parameters':{'cardiac_period':1.},'chambers':chambers,'vessels':vessels,'valves':valves,'junctions':junctions}
        self.assertEqual(len(m.parse_model(case)['vessels']),6)
        junctions[0]['outlet_vessels']=[3,2]
        with self.assertRaises(ValueError):m.parse_model(case)


if __name__=='__main__':unittest.main()
