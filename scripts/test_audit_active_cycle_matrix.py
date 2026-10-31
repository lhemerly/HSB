#!/usr/bin/env python3
"""Check singular-system analysis and malformed-input rejection."""
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    auditor=Path(__file__).with_name('audit_active_cycle_matrix.py')
    with tempfile.TemporaryDirectory(prefix='heart-matrix-audit-') as directory:
        root=Path(directory)
        matrix=root/'singular.txt';matrix.write_text('2\n0 1\n1 0\n0 0\n')
        out=root/'report.json'
        result=subprocess.run([sys.executable,str(auditor),str(matrix),'1',str(out)],capture_output=True,text=True,check=False)
        assert result.returncode==0,result.stderr
        report=json.loads(out.read_text())
        assert report['nullity']==1 and abs(report['left_null_rhs_fraction']-1.)<1e-12
        assert abs(report['least_squares_relative_residual']-1.)<1e-12
        for name,content,offset in [('nan','2\n0 1\n1 0\n0 nan\n','1'),('bad_offset','2\n0 1\n1 0\n0 0\n','2')]:
            source=root/f'{name}.txt';source.write_text(content)
            result=subprocess.run([sys.executable,str(auditor),str(source),offset,str(root/f'{name}-report.json')],capture_output=True,text=True,check=False)
            assert result.returncode!=0 and 'AssertionError' in result.stderr,(name,result.stderr)
        print('singular system accepted; malformed inputs rejected')


if __name__=='__main__':main()
