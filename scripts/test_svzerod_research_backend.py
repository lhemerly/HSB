#!/usr/bin/env python3
import json
from pathlib import Path
import subprocess
import tempfile
import unittest
from unittest import mock

import svzerod_research_backend as backend


def case():
    return {'simulation_parameters':{'number_of_cardiac_cycles':1,
            'number_of_time_pts_per_cardiac_cycle':3,
            'output_variable_based':True,'output_all_cycles':True}}


class BackendTests(unittest.TestCase):
    def test_case_limits_and_nonfinite_numbers(self):
        self.assertEqual(backend.validate_case(json.dumps(case()).encode())['expected_samples'],3)
        for key, value in [('number_of_cardiac_cycles',True), ('number_of_cardiac_cycles',31),
                           ('number_of_time_pts_per_cardiac_cycle',10002), ('output_all_cycles',False),
                           ('output_interval',True), ('use_cycle_to_cycle_error',True),
                           ('coupled_simulation',True), ('output_derivative',True)]:
            x=case();x['simulation_parameters'][key]=value
            with self.subTest(key=key),self.assertRaises(ValueError):
                backend.validate_case(json.dumps(x).encode())
        for raw in (b'{"x":1,"x":2}',b'{"x":NaN}',b'{"x":1e999}'):
            with self.assertRaises(ValueError):backend.validate_case(raw)

    def test_output_validation_rejects_bad_time_and_data(self):
        good='name,time,y\na,0,1\na,1,2\na,2,3\nb,0,4\nb,1,5\nb,2,6\n'
        with tempfile.TemporaryDirectory() as tmp:
            path=Path(tmp)/'out.csv';path.write_text(good)
            self.assertEqual(backend.validate_output(path,3)['field_names'],['a','b'])
            for bad in (good.replace('b,1,5','b,1.1,5'),good.replace('b,2,6','b,2,nan'),
                        good.replace('a,1,2','a,0,2'),good+'a,0,1\n',good.replace('b,2,6\n','')):
                path.write_text(bad)
                with self.assertRaises(ValueError):backend.validate_output(path,3)

    def test_success_failure_timeout_and_existing_directory(self):
        with tempfile.TemporaryDirectory() as tmp:
            root=Path(tmp);casepath=root/'case.json';casepath.write_text(json.dumps(case()))
            module=root/'svzerod.so';module.write_bytes(b'fixture-module')
            def success(args, **kwargs):
                Path(args[6]).write_text('name,time,y\na,0,1\na,1,2\na,2,3\n')
                return subprocess.CompletedProcess(args,0)
            kwargs={'unit_declaration':'unverified','provenance':'synthetic fixture'}
            with mock.patch.object(backend,'MODULE_SHA256',backend.digest(module.read_bytes())):
                with mock.patch.object(backend.subprocess,'run',side_effect=success):
                    result=backend.run(casepath,module,root/'ok',**kwargs)
                    self.assertEqual(result['status'],'passed')
                    self.assertEqual(result['output']['samples_per_field'],3)
                    with self.assertRaises(FileExistsError):backend.run(casepath,module,root/'ok',**kwargs)
                with mock.patch.object(backend.subprocess,'run',return_value=subprocess.CompletedProcess([],9)):
                    result=backend.run(casepath,module,root/'failure',**kwargs)
                    self.assertEqual(result['status'],'failed');self.assertEqual(result['exit_code'],9)
                    self.assertTrue((root/'failure/execution.json').exists())
                with mock.patch.object(backend.subprocess,'run',side_effect=subprocess.TimeoutExpired('fixture',1)):
                    result=backend.run(casepath,module,root/'timeout',**kwargs)
                    self.assertEqual(result['status'],'failed')
                    self.assertTrue((root/'timeout/execution.json').exists())
            with self.assertRaises(ValueError):backend.run(casepath,module,root/'badmodule',**kwargs)
            self.assertFalse((root/'badmodule').exists())


if __name__=='__main__':unittest.main()
