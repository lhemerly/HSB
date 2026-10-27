#!/usr/bin/env python3
"""Independently reconstruct Rust/Python pressure parity from saved arrays."""
import hashlib
import json
from pathlib import Path
import numpy as np
from audit_beltrami_velocity_pressure import analytic, independent_field
from direct_periodic_velocity_pressure import direct
from direct_mixed_velocity_pressure import direct12

REPORT=Path('docs/evidence/periodic-pressure-rust-parity.json')
OUTPUT=Path('docs/evidence/periodic-pressure-rust-audit.json')
BEL=Path('docs/evidence/beltrami-velocity-pressure.json')
MIX=Path('docs/evidence/mixed-velocity-pressure.json')
BEL_DIR=Path('data/direct-flow-validation/beltrami-v3')
BEL_OUT=Path('data/direct-flow-validation/beltrami-velocity-pressure-v1')
MIX_DIR=Path('data/direct-flow-validation/mixed-lattice-v2')
MIX_OUT=Path('data/direct-flow-validation/mixed-velocity-pressure-v1')


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def main():
    report=json.loads(REPORT.read_text());bel=json.loads(BEL.read_text());mixed=json.loads(MIX.read_text())
    if not report['passed'] or report['beltrami_diagnostic_sha256']!=sha(BEL) or report['mixed_diagnostic_sha256']!=sha(MIX):
        raise ValueError('parity report or source digest mismatch')
    if not all(sha(p)==h for p,h in report['selected_source_sha256'].items()):raise ValueError('selected source mismatch')
    saved=Path(report['run_dir']);bel_rows={'bel-'+x['name']:x for x in bel['runs']};mixed_rows={'mixed-'+x['key']:x for x in mixed['runs']}
    errors={k:0. for k in ('pressure_parity','velocity_parity','reported_pressure','reported_velocity','poisson_residual','divergence','direct8','direct12')}
    direct8=direct12_count=0
    for rec in report['runs']:
        name=rec['key'];n=rec['n'];directory=saved/name
        if sha(directory/'pressure.f64')!=rec['pressure_sha256'] or sha(directory/'velocity.f64')!=rec['velocity_sha256']:
            raise ValueError('Rust output digest mismatch')
        p=np.fromfile(directory/'pressure.f64',dtype='<f8').reshape(n,n,n)
        v=np.fromfile(directory/'velocity.f64',dtype='<f8').reshape(n,n,n,3)
        if name in bel_rows:
            row=bel_rows[name];source=BEL_DIR/row['name']/'velocity.f64'
            ep=BEL_OUT/(row['name']+'-pressure.npy');ev=BEL_OUT/(row['name']+'-velocity.npy')
            refv,refp=analytic(n)
        else:
            row=mixed_rows[name];source=MIX_DIR/row['variant']/f"mixed-{n}-{row['steps']}-{row['backend']}"/'velocity.f64'
            ep=MIX_OUT/(row['key']+'-pressure.npy');ev=MIX_OUT/(row['key']+'-velocity.npy')
            refp=np.load(MIX_OUT/f'reference-{n}-pressure.npy',allow_pickle=False)
            refv=np.load(MIX_OUT/f'reference-{n}-velocity.npy',allow_pickle=False)
        if sha(source)!=row['input_velocity_sha256'] or sha(ep)!=row['pressure_sha256'] or sha(ev)!=row['velocity_sha256']:
            raise ValueError('frozen field digest mismatch')
        pp=np.load(ep,allow_pickle=False);pv=np.load(ev,allow_pickle=False)
        pnorm=float(np.linalg.norm(p-pp)/np.linalg.norm(refp));vnorm=float(np.linalg.norm(v-pv)/np.linalg.norm(refv))
        errors['pressure_parity']=max(errors['pressure_parity'],pnorm);errors['velocity_parity']=max(errors['velocity_parity'],vnorm)
        errors['reported_pressure']=max(errors['reported_pressure'],abs(pnorm-rec['pressure_normalized_difference']))
        errors['reported_velocity']=max(errors['reported_velocity'],abs(vnorm-rec['velocity_normalized_difference']))
        pres,div=independent_field(v,p);errors['poisson_residual']=max(errors['poisson_residual'],pres);errors['divergence']=max(errors['divergence'],div)
        if name in bel_rows and n==8:
            original=np.fromfile(source,dtype='<f8').reshape(n,n,n,3);dv,dp=direct(original,.004,1060.);direct8+=1
            errors['direct8']=max(errors['direct8'],float(np.linalg.norm(dp-p)/np.linalg.norm(refp)),float(np.linalg.norm(dv-v)/np.linalg.norm(refv)))
        if name in mixed_rows and n==12:
            original=np.fromfile(source,dtype='<f8').reshape(n,n,n,3);dv,dp=direct12(original);direct12_count+=1
            errors['direct12']=max(errors['direct12'],float(np.linalg.norm(dp-p)/np.linalg.norm(refp)),float(np.linalg.norm(dv-v)/np.linalg.norm(refv)))
    checks={'count':len(report['runs'])==30,'direct_counts':direct8==2 and direct12_count==4,
        'parity':max(errors['pressure_parity'],errors['velocity_parity'])<=1e-9,
        'reported_metrics':max(errors['reported_pressure'],errors['reported_velocity'])<=1e-12,
        'poisson_divergence':max(errors['poisson_residual'],errors['divergence'])<=1e-10,
        'direct_dft':max(errors['direct8'],errors['direct12'])<=1e-9}
    out={'schema':'hemo-periodic-pressure-rust-audit-v1','passed':all(checks.values()),'checks':checks,'maximum_errors':errors,
        'parity_report_sha256':sha(REPORT),'audit_source_sha256':sha(__file__),
        'scope':'independent arithmetic and direct DFT on saved periodic data; not clinical or nonperiodic validation'}
    OUTPUT.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2));return 0 if out['passed'] else 1


if __name__=='__main__':raise SystemExit(main())
