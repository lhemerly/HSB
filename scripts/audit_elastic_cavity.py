#!/usr/bin/env python3
"""Independently audit static cavity cases with high-precision bisection."""
import argparse
from decimal import Decimal, localcontext
import hashlib
import json
from pathlib import Path
import subprocess


def sha(path):
    with Path(path).open('rb') as stream:
        return hashlib.file_digest(stream, 'sha256').hexdigest()


def reference(run):
    with localcontext() as context:
        context.prec = 70
        e, nu, p0, bulk = (Decimal(str(run[x])) for x in ('young','poisson','p0','bulk'))
        stiffness = e*(1-nu)/((1+nu)*(1-2*nu))
        def residual(u):
            return stiffness*u - p0 + bulk*u/(1+u)
        lo, hi = Decimal(0), Decimal(1)
        if residual(lo) > 0 or residual(hi) < 0:
            raise ValueError('reference solution is not bracketed')
        for _ in range(240):
            mid = (lo+hi)/2
            if residual(mid) > 0:
                hi = mid
            else:
                lo = mid
        u = (lo+hi)/2
        return float(u), float(stiffness*u), float(stiffness*u*u/2)


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output',type=Path,required=True)
    args=parser.parse_args()
    command=['cargo','run','--quiet','--release','--locked','-p','hemo-coupling','--features','elastic-cavity','--example','elastic_cavity_fixture']
    process=subprocess.run(command,check=True,text=True,stdout=subprocess.PIPE,stderr=subprocess.PIPE)
    cases=json.loads(process.stdout)['runs']
    expected=[(100.,1e6,.5),(100.,1e6,1.),(100.,0.,.5),(0.,1e6,.5)]
    if len(cases)!=len(expected):
        raise ValueError('fixture case count')
    reports=[]
    for run, expected_input in zip(cases,expected,strict=True):
        if (run['p0'],run['bulk'],run['relaxation'])!=expected_input or (run['young'],run['poisson'])!=(1e6,.3):
            raise ValueError('fixture configuration')
        u,p,energy=reference(run)
        values=run['interface_displacements']
        if len(values)!=4 or any(len(v)!=3 for v in values):
            raise ValueError('fixture displacement shape')
        displacement_error=max(abs(v[0]-u) for v in values)
        transverse=max(abs(v[i]) for v in values for i in (1,2))
        pressure_error=abs(run['pressure']-p)
        volume_error=abs(run['volume']-(1.+u))
        energy_error=abs(run['strain_energy']-energy)
        work_error=max(abs(run['fluid_work']-run['solid_work']),abs(run['solid_work']-2*run['strain_energy']),abs(run['fluid_work']-run['pressure_volume_work']))
        passed=(pressure_error<=2e-8 and displacement_error<=2e-12 and volume_error<=2e-12 and transverse<=1e-14
                and energy_error<=1e-10 and work_error<=1e-10 and run['residual']<=1e-8 and run['kinematic_error']<=1e-11 and run['cell_gcl']<=1e-12)
        reports.append({'inputs':expected_input,'reference_displacement_m':u,'reference_pressure_pa':p,'reference_energy_j':energy,
                        'pressure_error_pa':pressure_error,'displacement_error_m':displacement_error,'volume_error_m3':volume_error,
                        'energy_error_j':energy_error,'work_error_j':work_error,'iterations':run['iterations'],'passed':passed})
    report={'schema':'hemo-static-elastic-cavity-audit-v1','command':command,'fixture_stdout_sha256':hashlib.sha256(process.stdout.encode()).hexdigest(),
            'script_sha256':sha(__file__),'fixture_source_sha256':sha('crates/hemo-coupling/examples/elastic_cavity_fixture.rs'),
            'runs':reports,'passed':all(r['passed'] for r in reports),
            'scope':'synthetic quasi-static slab and lumped compressible pressure; no fluid momentum or dynamic FSI'}
    args.output.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report,indent=2))
    return 0 if report['passed'] else 1


if __name__=='__main__':
    raise SystemExit(main())
