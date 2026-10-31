#!/usr/bin/env python3
"""Exercise the active-circulation arithmetic audit with altered traces."""
import copy
import json
import subprocess
import sys
import tempfile
from pathlib import Path


def main():
    if len(sys.argv) != 2:
        raise SystemExit('usage: test_audit_active_fsi_circulation.py TRACE_JSON')
    original = json.loads(Path(sys.argv[1]).read_bytes())
    auditor = Path(__file__).with_name('audit_active_fsi_circulation.py')
    with tempfile.TemporaryDirectory(prefix='heart-active-circuit-guards-') as directory:
        root = Path(directory)
        for case in ('valid','pressure','compartment','circuit','exchange','source','fluid'):
            data=copy.deepcopy(original); row=data['circulation']['observations'][0]
            if case=='pressure': row['port_pressures_pa'][0] += 1.
            elif case=='compartment': row['compartment_volumes_m3'][0] += 1e-8
            elif case=='circuit': row['circuit_volume_m3'] += 1e-8
            elif case=='exchange': row['port_relative_volumes_m3'][0] += 1e-8
            elif case=='source': row['source_start_m3_s'][0] += 1e-3
            elif case=='fluid': row['fluid_volume_m3'] += 1e-8
            path=root/f'{case}.json';path.write_text(json.dumps(data))
            result=subprocess.run([sys.executable,str(auditor),str(path),str(root/f'{case}-report.json')],
                                  capture_output=True,text=True,check=False)
            if case=='valid': assert result.returncode==0,result.stderr
            else: assert result.returncode!=0 and 'AssertionError' in result.stderr,(case,result.stderr)
            print(case,'accepted' if case=='valid' else 'rejected')


if __name__ == '__main__': main()
