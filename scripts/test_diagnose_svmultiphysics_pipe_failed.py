"""Guard tests for the failed-pipe diagnostic wrapper; no solver is run."""
import contextlib
import hashlib
import io
import json
from pathlib import Path
import runpy
import sys
import tempfile
import unittest
from unittest.mock import patch

SCRIPT = Path(__file__).with_name('diagnose_svmultiphysics_pipe_failed.py')

class FailedDiagnosticTests(unittest.TestCase):
    def setUp(self):
        self.temp = tempfile.TemporaryDirectory()
        self.addCleanup(self.temp.cleanup)
        self.root = Path(self.temp.name)
        self.paths = [self.root/name for name in ('map','fluid','solid','trace','continuity','step','sequence','report')]
        mapping, fluid, solid, trace, continuity, step, sequence, self.output = self.paths
        for path in (mapping,fluid,solid,trace):
            path.write_text(path.name)
        digest = lambda p: hashlib.sha256(p.read_bytes()).hexdigest()
        audit = {'schema':'heart-pipe-fsi-continuity-audit-v1','checks_passed':False,'failed_row_count':2,'maximum_row_limit_ratio':2.0,'trace_sha256':digest(trace),'fluid_sha256':digest(fluid)}
        continuity.write_text(json.dumps(audit))
        step.write_text(json.dumps({'schema':'heart-svmultiphysics-pipe-sequence-step-result-v1','step':5,'solver_status':'accepted','trace_sha256':digest(trace),'continuity_audit_sha256':digest(continuity),'solver_source_commit':'abc','independent_coupled_audit':'failed: residual'}))
        sequence.write_text(json.dumps({'schema':'heart-svmultiphysics-pipe-sequence-completion-result-v1','solver_exit_code':0,'sequence_audit_exit_code':1,'solver_source_commit':'abc'}))
    def execute(self):
        def fake_compare(command, check):
            self.assertTrue(check)
            Path(command[6]).write_text(json.dumps({'heart_trace_sha256':hashlib.sha256(self.paths[3].read_bytes()).hexdigest(),'scientific_acceptance':False}))
        with patch.object(sys,'argv',[str(SCRIPT),*(str(p) for p in self.paths)]), patch('subprocess.run',side_effect=fake_compare), contextlib.redirect_stdout(io.StringIO()):
            runpy.run_path(str(SCRIPT),run_name='__main__')
    def test_failed_result_is_explicit_and_output_is_exclusive(self):
        self.execute()
        result = json.loads(self.output.read_text())
        self.assertEqual(result['status'],'not_accepted')
        self.assertFalse(result['scientific_acceptance'])
        self.assertFalse(result['independent_continuity_checks_passed'])
        before = self.output.read_bytes()
        with self.assertRaises(FileExistsError):
            self.execute()
        self.assertEqual(self.output.read_bytes(),before)
    def test_rejects_passed_audit_and_mismatched_provenance(self):
        for index,key,value in [(4,'checks_passed',True),(4,'trace_sha256','bad'),(5,'solver_source_commit','different'),(5,'independent_coupled_audit','passed'),(6,'sequence_audit_exit_code',0)]:
            path = self.paths[index]
            original = path.read_text()
            data = json.loads(original)
            data[key] = value
            path.write_text(json.dumps(data))
            with self.assertRaises(ValueError):
                self.execute()
            self.assertFalse(self.output.exists())
            path.write_text(original)

if __name__ == '__main__':
    unittest.main()
