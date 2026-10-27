#!/usr/bin/env python3
"""Create the declared SI manifest for the previously archived toy circuit."""
import argparse,hashlib,json
from pathlib import Path

PA=133.322387415
def sha(path):
    with open(path,'rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()
def scenario(name,systemic):
    def vascular(initial,unstressed,compliance):
        return {'initial_volume_m3':initial*1e-6,'unstressed_volume_m3':unstressed*1e-6,'pressure_law':{'kind':'vascular','compliance_m3_per_pa':compliance*1e-6/PA,'reference_pressure_pa':0.}}
    def chamber(initial,lo,hi,atrium):
        return {'initial_volume_m3':initial*1e-6,'unstressed_volume_m3':10.*1e-6,'pressure_law':{'kind':'chamber','minimum_elastance_pa_per_m3':lo*PA*1e6,
            'maximum_elastance_pa_per_m3':hi*PA*1e6,'period_s':.8,'active_fraction':.2 if atrium else .4,'phase':.75 if atrium else 0.}}
    compartments=[chamber(93.,.06,2.,False),vascular(835.,700.,1.5),vascular(3000.,2500.,100.),chamber(90.,.05,.25,True),
        chamber(176.,.03,.8,False),vascular(175.,100.,5.),vascular(550.,400.,25.),chamber(130.,.05,.25,True)]
    edges=[(0,1,.01,True),(1,2,systemic,False),(2,3,.02,False),(3,4,.005,True),(4,5,.005,True),
        (5,6,.1,False),(6,7,.005,False),(7,0,.005,True),(0,4,.5,False)]
    links=[{'from':a,'to':b,'forward_resistance_pa_s_per_m3':r*PA*1e6,'reverse_resistance_pa_s_per_m3':(r*1e4 if valve else r)*PA*1e6} for a,b,r,valve in edges]
    return {'id':name,'compartments':compartments,'connections':links}
def create():
    source=Path('data/circuit-integrated-transfers-v1/sources/crates/hemo-solver-0d/examples/synthetic_shunt.rs')
    previous=Path('data/circuit-comparison-v2/results.json')
    return {'schema_version':1,'case_kind':'synthetic','case_id':'synthetic-eight-compartment-shunt',
      'source_description':'Eight-compartment toy circulation and resistive shunt; synthetic numerical fixture, not patient data.',
      'source_revision':'prior-fixture-sha256:'+sha(source)+'; prior-comparison-results-sha256:'+sha(previous),
      'scenarios':[scenario('low',.8),scenario('nominal',1.),scenario('high',1.2)],
      'candidates':[{'id':'partial','connection_index':8,'restriction':{'kind':'resistance_multiplier','multiplier':4.}},
                    {'id':'closed','connection_index':8,'restriction':{'kind':'closed'}}],
      'plan':{'period_s':.8,'cycles':500,'samples_per_cycle':200,'integrator':{'relative_tolerance':1e-8,'absolute_tolerance_m3':1e-14,
          'initial_step_s':1e-4,'minimum_step_s':1e-10,'maximum_step_s':.004,'maximum_attempts':2000000},
          'limits':{'maximum_relative_volume_drift':1e-9,'maximum_periodic_volume_difference':.005,'periodic_volume_floor_m3':1e-6,
              'node_balance_absolute_m3':1e-13,'node_balance_relative':1e-10}}}
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    a.output.parent.mkdir(parents=True,exist_ok=True)
    with a.output.open('x') as f:json.dump(create(),f,indent=2);f.write('\n')
