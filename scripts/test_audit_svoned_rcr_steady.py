#!/usr/bin/env python3
import json
from pathlib import Path
import shutil
import sys
import tempfile
import unittest
import audit_svoned_rcr_steady as audit

UPSTREAM=Path(sys.argv[1]);HEART=Path(sys.argv[2])

class SvOneDAuditTests(unittest.TestCase):
    def test_reference_and_mutations(self):
        baseline=audit.compare(UPSTREAM,HEART,matched=True)
        self.assertFalse(baseline['upstream_log_gates']['no_solver_error_lines'])
        self.assertEqual(baseline['upstream_error_line_count'],27)
        self.assertTrue(baseline['upstream_log_gates']['completed'])
        self.assertTrue(all(baseline['upstream_endpoint_gates'].values()))
        self.assertTrue(all(baseline['comparison_gates'].values()))
        with tempfile.TemporaryDirectory() as temp:
            d=Path(temp);work=d/'reference';shutil.copytree(UPSTREAM,work)
            log=work/'oned.log';original_log=log.read_text();log.write_text('\n'.join(line for line in original_log.splitlines() if not line.lstrip().lower().startswith('error:')))
            self.assertTrue(audit.compare(work,HEART,True)['upstream_log_gates']['no_solver_error_lines'])
            log.write_text(original_log)
            heart=d/'heart.log';original=HEART.read_text();heart.write_text(original)
            marker='SVONED_HEART '
            lines=original.splitlines();idx=next(i for i,line in enumerate(lines) if marker in line)
            record=json.loads(lines[idx].split(marker,1)[1]);record['cells'][10]['pressure']+=100.
            lines[idx]=marker+json.dumps(record);heart.write_text('\n'.join(lines))
            self.assertFalse(audit.compare(work,heart,True)['comparison_gates']['pressure_vs_external'])
            record['stiffness_pa']=1.;lines[idx]=marker+json.dumps(record);heart.write_text('\n'.join(lines))
            with self.assertRaises(ValueError):audit.compare(work,heart,True)
            heart.write_text(original)
            flow=work/'results_tube_rcr_seg0_flow.dat';rows=flow.read_text().splitlines()
            rows[-1]='0 99';flow.write_text('\n'.join(rows))
            self.assertFalse(audit.compare(work,heart,True)['upstream_endpoint_gates']['outlet_flow'])
            flow.write_text('\n'.join(rows[:-1]))
            with self.assertRaises(ValueError):audit.compare(work,heart,True)

if __name__=='__main__':unittest.main(argv=[sys.argv[0]])
