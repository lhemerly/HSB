import copy,json,subprocess,sys,tempfile,unittest
from pathlib import Path
from unittest.mock import patch
import numpy as np
import coronary_periodic_reference as ref

class AdmissionTests(unittest.TestCase):
    def setUp(self):
        self.tmp=tempfile.TemporaryDirectory();self.root=Path(self.tmp.name);self.reference=self.root/'reference';self.reference.mkdir();self.case=self.root/'case';self.case.mkdir()
        self.policy=self.root/'policy.json';self.diag=self.root/'diagnostic.json';self.audit=self.root/'audit.json';self.time=self.root/'time.json'
        self.hashes={}
        for name in ref.FILES:
            (self.reference/name).write_bytes(('fixture '+name).encode());self.hashes[name]=ref.digest(self.reference/name)
        self.manifest={'case':'fixture','split':'training_candidate','physical_units_verified':False,'timestamps_verified':False,'output_sha256':self.hashes}
        self._write(self.reference/'preparation.json',self.manifest);self.reference_sha=ref.digest(self.reference/'preparation.json')
        self.package={'schema':ref.case_data.SCHEMA,'case':'fixture','split':'train','physical_units_verified':False,'timestamps_verified':False,'scientific_acceptance':False,'evaluation_assets_loaded':False,'source_steps':[0,5,10],'input_sha256':{'source':self.reference_sha}}
        self._write(self.case/'preparation.json',self.package)
        self.t={'schema':'hemo-coronary-source-time-consistency-v1','case':'fixture','prepared_manifest_sha256':self.reference_sha,'physical_units_verified':False,'timestamps_verified':False,'source_timestep':.1,'source_period':1.,'first_source_step':0,'last_source_step':10,'source_step_stride':5,'samples':3,'results':{'consistent_with_hypothesis':True,'normalized_rmse':.001,'phase_shift_control_normalized_rmse':.2,'double_timestep_control_normalized_rmse':.3}}
        self.r={'schema':'coronary-cycle-closure-v1','case':'fixture','split':'training_candidate','prepared_manifest_sha256':self.reference_sha,'plan_sha256':'a'*64,'input_sha256':self.hashes,'source_steps':[0,5,10],'physical_units_verified':False,'timestamps_verified':False,'clinical_validation':False,'reserved_evaluation_loaded':False,'full_volume_end_start':{'velocity_relative_l2':.005,'mean_free_pressure_relative_l2':.007},'half_period_control':{'velocity_relative_l2':.2,'mean_free_pressure_relative_l2':.4},'boundary':{'endpoint_port_vector_relative_l2':.002,'rms_net_over_inlet_rms':.001},'gates':{k:True for k in ref.GATES},'failed_gates':[],'passed_all_diagnostic_gates':True}
        self.a={'schema':'coronary-cycle-closure-audit-v1','passed':True,'physical_units_verified':False,'timestamps_verified':False,'clinical_validation':False,'reserved_evaluation_loaded':False,'input_sha256':self.hashes,'diagnostic_failed_gates':[],'lumped_half_and_endpoint_relative_l2':[[.2,.4],[.005,.007]],'boundary_rms_net_over_inlet_rms':.001,'boundary_endpoint_vector_difference':.002}
        self.sync()
    def tearDown(self):self.tmp.cleanup()
    def _write(self,path,obj):path.write_text(json.dumps(obj,allow_nan=False)+'\n')
    def sync(self):
        self._write(self.time,self.t);self.r['source_time_record_sha256']=ref.digest(self.time);self._write(self.diag,self.r);self.a['diagnostic_sha256']=ref.digest(self.diag);self._write(self.audit,self.a)
        p={'schema':ref.POLICY_SCHEMA,'case':'fixture','source_only':True,'physical_units_verified':False,'timestamps_verified':False,'clinical_validation':False,'reference_manifest_sha256':self.reference_sha,'diagnostic_sha256':ref.digest(self.diag),'audit_sha256':ref.digest(self.audit),'time_evidence_sha256':ref.digest(self.time),'diagnostic_plan_sha256':'a'*64,'reference_inputs_sha256':self.hashes}
        self._write(self.policy,p)
    def assess(self):return ref.assess(self.policy,self.reference,self.diag,self.audit,self.time,self.case)
    def load(self):return ref.load_periodic_reference(self.policy,self.reference,self.diag,self.audit,self.time,self.case)
    def test_passing_fixture_and_target_load_order(self):
        value=self.assess();self.assertTrue(value['eligible']);self.assertFalse(value['physical_units_verified']);self.assertFalse(value['clinical_validation'])
        loaded={'case':'fixture','source_sha256':{'preparation.json':ref.digest(self.case/'preparation.json')},'geometry':{'source_steps':np.array([0,5,10])}}
        with patch.object(ref.case_data,'load_case',return_value=loaded) as loader:
            result,assessment=self.load();self.assertIs(result,loaded);self.assertTrue(assessment['eligible']);loader.assert_called_once_with(self.case,with_training_targets=True)
    def test_passing_fixture_loads_real_case_arrays_after_admission(self):
        n=4;node_ids=np.arange(n);steps=np.array([0,5,10]);edges=np.array([[0,1],[1,0]],dtype=np.int64)
        geometry={'positions_m':np.array([[0.,0.,0.],[.1,0.,0.],[0.,.1,0.],[0.,0.,.1]]),
            'volume_node_ids':node_ids,'mesh_edges':edges,'integration_weight_m3':np.ones(n)*1e-6,
            'port_labels':np.array([2,3]),'port_positions_m':np.array([[0.,0.,0.],[.1,.1,0.]]),
            'port_normals':np.array([[-1.,0.,0.],[1.,0.,0.]]),'port_area_m2':np.array([1e-4,1e-4]),
            'port_is_inlet':np.array([True,False]),'port_distance_m':np.ones((n,2))*.1,
            'port_gradient_direction':np.broadcast_to(np.array([1.,0.,0.]),(n,2,3)).copy(),
            'nearest_wall_vertex_distance_m':np.ones(n)*.1,
            'nearest_wall_vertex_direction':np.broadcast_to(np.array([0.,1.,0.]),(n,3)).copy(),
            'source_step_interval':np.array(.5)}
        conditions={'inlet_outward_flow_m3_s':np.array([-1e-6,-1e-6,-1e-6]),'outlet_pressure_pa':np.full((3,1),10000.),'outlet_labels':np.array([3]),'source_steps':steps}
        targets={'fields_declared_si':np.ones((3,n,4)),'source_steps':steps,'volume_node_ids':node_ids}
        regions={'weights':np.ones((1,n)),'names':np.array(['synthetic']),'volume_node_ids':node_ids}
        for name,values in [('geometry.npz',geometry),('conditions.npz',conditions),('targets.npz',targets),('regions.npz',regions)]:np.savez(self.case/name,**values)
        self.package['source_units_status']='declared_unverified';self.package['output_sha256']={name:ref.digest(self.case/name) for name in ['geometry.npz','conditions.npz','targets.npz','regions.npz']}
        self._write(self.case/'preparation.json',self.package)
        loaded,assessment=self.load()
        self.assertTrue(assessment['eligible']);self.assertEqual(loaded['case'],'fixture')
        self.assertEqual(loaded['source_truth'].shape,(3,n,4));self.assertFalse(loaded['physical_units_verified'])
    def test_correctly_bound_failure_rejects_before_target_load(self):
        self.r['full_volume_end_start']['velocity_relative_l2']=.5;self.r['gates']['end_start_velocity']=False;self.r['failed_gates']=['end_start_velocity'];self.r['passed_all_diagnostic_gates']=False
        self.a['diagnostic_failed_gates']=['end_start_velocity'];self.a['lumped_half_and_endpoint_relative_l2'][1][0]=.5;self.sync()
        with patch.object(ref.case_data,'load_case') as loader:
            with self.assertRaises(ref.PeriodicReferenceRejected) as error:self.load()
            self.assertEqual(error.exception.assessment['reasons'],['end_start_velocity']);loader.assert_not_called()
    def test_gate_inconsistency_and_audit_mismatch_rejected(self):
        self.r['full_volume_end_start']['velocity_relative_l2']=.5;self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
        self.r['full_volume_end_start']['velocity_relative_l2']=.005;self.a['lumped_half_and_endpoint_relative_l2'][1][0]=.02;self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
        self.a['lumped_half_and_endpoint_relative_l2'][1][0]=.005;self.a['passed']=False;self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
    def test_wrong_case_steps_controls_and_package_binding_rejected(self):
        original=copy.deepcopy(self.package);self.package['case']='other';self._write(self.case/'preparation.json',self.package)
        with self.assertRaises(ref.EvidenceError):self.assess()
        self.package=copy.deepcopy(original);self.package['input_sha256']={'other':'x'};self._write(self.case/'preparation.json',self.package)
        with self.assertRaises(ref.EvidenceError):self.assess()
        self.package=copy.deepcopy(original);self.package['source_steps']=[0,4,10];self._write(self.case/'preparation.json',self.package)
        with self.assertRaises(ref.EvidenceError):self.assess()
        self._write(self.case/'preparation.json',original);self.t['results']['phase_shift_control_normalized_rmse']=.01;self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
        self.t['results']['phase_shift_control_normalized_rmse']=.2;self.t['source_period']=2.;self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
    def test_artifact_tamper_missing_and_policy_claims_rejected(self):
        (self.reference/'mesh.npz').write_bytes(b'bad')
        with self.assertRaises(ref.EvidenceError):self.assess()
        (self.reference/'mesh.npz').write_bytes(b'fixture mesh.npz');self.audit.unlink()
        with self.assertRaises(FileNotFoundError):self.assess()
        self.sync();p=json.loads(self.policy.read_text());p['physical_units_verified']=True;self._write(self.policy,p)
        with self.assertRaises(ref.EvidenceError):self.assess()
    def test_inconsistent_gate_boolean_rejected(self):
        self.r['gates']['end_start_velocity']=1;self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
    def test_fixed_gate_boundaries_and_half_period_identity(self):
        self.r['full_volume_end_start']['velocity_relative_l2']=.01
        self.r['full_volume_end_start']['mean_free_pressure_relative_l2']=.01
        self.r['half_period_control']['velocity_relative_l2']=.1
        self.r['boundary']['endpoint_port_vector_relative_l2']=.01
        self.r['boundary']['rms_net_over_inlet_rms']=.01
        self.a['lumped_half_and_endpoint_relative_l2']=[[.1,.4],[.01,.01]]
        self.a['boundary_rms_net_over_inlet_rms']=.01
        self.a['boundary_endpoint_vector_difference']=.01
        self.sync();self.assertTrue(self.assess()['eligible'])
        self.r['source_steps']=[0,4,10];self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
        self.r['source_steps']=[0,5,10];self.t['results']['normalized_rmse']=-1.;self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
    def test_oversized_policy_is_rejected(self):
        self.policy.write_bytes(b' '*(ref.JSON_LIMIT+1))
        with self.assertRaises(ref.EvidenceError):self.assess()
    def test_giant_step_range_is_rejected_before_allocation(self):
        self.r['source_steps']=[0,500_000_000_000,1_000_000_000_000]
        self.t['source_timestep']=1e-12;self.t['last_source_step']=1_000_000_000_000;self.t['source_step_stride']=1
        self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
    def test_no_claim_of_verified_units_or_evaluation_use(self):
        self.r['reserved_evaluation_loaded']=True;self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
        self.r['reserved_evaluation_loaded']=False;self.package['timestamps_verified']=True
        self._write(self.case/'preparation.json',self.package);self.sync()
        with self.assertRaises(ref.EvidenceError):self.assess()
    def test_cli_refuses_input_directory_and_overwrite(self):
        script=Path('scripts/coronary_periodic_reference.py')
        args=[sys.executable,str(script),'--policy',str(self.policy),'--reference',str(self.reference),'--diagnostic',str(self.diag),'--audit',str(self.audit),'--time',str(self.time),'--case',str(self.case),'--output']
        inside=self.reference/'new.json';p=subprocess.run(args+[str(inside)],capture_output=True,text=True)
        self.assertNotEqual(p.returncode,0);self.assertFalse(inside.exists())
        existing=self.root/'existing.json';existing.write_bytes(b'original')
        p=subprocess.run(args+[str(existing)],capture_output=True,text=True)
        self.assertNotEqual(p.returncode,0);self.assertEqual(existing.read_bytes(),b'original')
    def test_real_case_is_rejected_without_loading_targets(self):
        policy=Path('docs/evidence/coronary-periodic-reference-policy.json');case=Path('data/healthy-case-validation/prepared')
        if not policy.exists() or not case.exists():self.skipTest('public development fixture not available')
        with patch.object(ref.case_data,'load_case') as loader:
            with self.assertRaises(ref.PeriodicReferenceRejected) as error:
                ref.load_periodic_reference(policy,Path('data/coronary-healthy-validation/prepared-v5'),Path('docs/evidence/coronary-cycle-closure.json'),Path('docs/evidence/coronary-cycle-closure-audit.json'),Path('docs/evidence/coronary-healthy-time-consistency.json'),case)
            self.assertEqual(error.exception.assessment['reasons'],['end_start_velocity','end_start_mean_free_pressure']);loader.assert_not_called()
if __name__=='__main__':unittest.main()
