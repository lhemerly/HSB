#!/usr/bin/env python3
"""Independently check archived mixed pressure diagnostics and interpolation."""
import hashlib
import json
from pathlib import Path
import numpy as np
from direct_mixed_velocity_pressure import direct12
from audit_beltrami_velocity_pressure import independent_field

ROOT=Path('data/direct-flow-validation/mixed-lattice-v2')
REF=Path('data/direct-flow-validation/mixed-reference-v1/mixed-72-40')
OUT=Path('data/direct-flow-validation/mixed-velocity-pressure-v1')
REPORT=Path('docs/evidence/mixed-velocity-pressure.json')
FROZEN=Path('docs/evidence/mixed-flow-lattice.json')
AUDIT=Path('docs/evidence/mixed-velocity-pressure-audit.json')
REFERENCE_AUDIT=Path('docs/evidence/mixed-flow-reference.json')
LATTICE_AUDIT=Path('docs/evidence/mixed-flow-lattice-audit.json')


def sha(path):
    with Path(path).open('rb') as f:return hashlib.file_digest(f,'sha256').hexdigest()


def direct_sample(values,target,idx):
    n=values.shape[0];frequencies=np.rint(np.fft.fftfreq(n)*n).astype(int)
    kz,ky,kx=np.meshgrid(frequencies,frequencies,frequencies,indexing='ij')
    allowed=(abs(kx)<target/2)&(abs(ky)<target/2)&(abs(kz)<target/2)
    z,y,x=idx
    phase=np.exp(2j*np.pi*(kz*((z+.5)/target-.5/n)+ky*((y+.5)/target-.5/n)+kx*((x+.5)/target-.5/n)))
    coefficients=np.fft.fftn(values,axes=(0,1,2))/(n**3)
    if values.ndim==4:return np.sum(coefficients*(allowed*phase)[...,None],axis=(0,1,2))
    return np.sum(coefficients*allowed*phase)


def main():
    d=json.loads(REPORT.read_text());frozen=json.loads(FROZEN.read_text());refaudit=json.loads(REFERENCE_AUDIT.read_text());lataudit=json.loads(LATTICE_AUDIT.read_text())
    if not d['passed'] or not all(d['formulation_checks'].values()) or not lataudit['passed'] or not refaudit['passed']:
        raise ValueError('diagnostic or frozen audit failed')
    if (d['frozen_campaign_sha256']!=sha(FROZEN) or d['frozen_lattice_audit_sha256']!=sha(LATTICE_AUDIT)
        or d['frozen_reference_audit_sha256']!=sha(REFERENCE_AUDIT) or d['reference_report_sha256']!=sha(REF/'report.json')
        or not all(sha(p)==h for p,h in d['selected_source_sha256'].items())):
        raise ValueError('provenance mismatch')
    if frozen['gates']['corrected-cpu']['pressure_time_sensitivity'] or frozen['gates']['corrected-vulkan']['pressure_time_sensitivity'] or not frozen['original_beltrami_failed']:
        raise ValueError('original failures no longer established')
    rr=json.loads((REF/'report.json').read_text())
    if sha(REF/'report.json')!=refaudit['report_sha256']['mixed-72-40'] or any(sha(REF/k)!=v for k,v in rr['output_sha256'].items()):
        raise ValueError('reference hash mismatch')
    rv=np.fromfile(REF/'velocity.f64',dtype='<f8').reshape(72,72,72,3)
    rp=np.fromfile(REF/'pressure.f64',dtype='<f8').reshape(72,72,72)
    refs={};errors={'reference_sample':0.,'frozen_metrics':0.,'derived_metrics':0.,'comparisons':0.,'poisson_residual':0.,'projected_divergence':0.,'direct12_velocity':0.,'direct12_pressure':0.}
    for n in (12,24,48):
        vp=OUT/f'reference-{n}-velocity.npy';pp=OUT/f'reference-{n}-pressure.npy'
        if sha(vp)!=d['reference_sample_sha256'][str(n)]['velocity'] or sha(pp)!=d['reference_sample_sha256'][str(n)]['pressure']:
            raise ValueError('reference sample hash mismatch')
        vel=np.load(vp,allow_pickle=False);p=np.load(pp,allow_pickle=False);refs[n]=(vel,p)
        for idx in ((0,0,0),(n//3,n//4,n//2)):
            errors['reference_sample']=max(errors['reference_sample'],float(np.max(np.abs(direct_sample(rv,n,idx)-vel[idx]))),float(abs(direct_sample(rp,n,idx)-p[idx])))
    rows={(r['variant'],r['name']):r for r in frozen['runs']};arrays={};count_direct=0
    for run in d['runs']:
        key=run['key'];variant=run['variant'];backend=run['backend'];n=run['n'];steps=run['steps']
        archived=rows[(variant,f'mixed-{n}-{steps}-{backend}')];path=ROOT/variant/archived['name']
        if any(sha(path/name)!=archived['output_sha256'][name] for name in ('velocity.f64','density.f64','report.json')):
            raise ValueError('archived data mismatch')
        if sha(path/'velocity.f64')!=run['input_velocity_sha256'] or sha(path/'density.f64')!=run['input_density_sha256']:
            raise ValueError('input hash mismatch')
        v=np.fromfile(path/'velocity.f64',dtype='<f8').reshape(n,n,n,3);density=np.fromfile(path/'density.f64',dtype='<f8').reshape(n,n,n)
        vp=OUT/(key+'-velocity.npy');pp=OUT/(key+'-pressure.npy')
        if sha(vp)!=run['velocity_sha256'] or sha(pp)!=run['pressure_sha256']:raise ValueError('diagnostic field hash mismatch')
        projected=np.load(vp,allow_pickle=False);pressure=np.load(pp,allow_pickle=False);vr,pr=refs[n]
        denv=np.linalg.norm(vr);denp=np.linalg.norm(pr);meta=archived['report']
        eos=(meta['spacing_m']/meta['timestep_s'])**2/3*(density-density.mean())
        velerr=float(np.linalg.norm(v-vr)/denv);eoserr=float(np.linalg.norm(eos-pr)/denp)
        errors['frozen_metrics']=max(errors['frozen_metrics'],abs(velerr-frozen['metrics'][key]['velocity_error']),abs(eoserr-frozen['metrics'][key]['pressure_error']),
            abs(velerr-run['velocity_error_before_projection']),abs(eoserr-run['eos_pressure_error']))
        derived=[float(np.linalg.norm(projected-vr)/denv),float(np.linalg.norm(pressure-pr)/denp),
            float(np.linalg.norm(projected-v)/np.linalg.norm(v)),float(np.linalg.norm(pressure-eos)/denp)]
        reported=[run['velocity_error_after_projection'],run['poisson_pressure_error'],run['velocity_projection_filter_change'],run['poisson_vs_eos_difference_over_reference']]
        errors['derived_metrics']=max(errors['derived_metrics'],*(abs(a-b) for a,b in zip(derived,reported,strict=True)))
        residual,div=independent_field(projected,pressure)
        errors['poisson_residual']=max(errors['poisson_residual'],residual);errors['projected_divergence']=max(errors['projected_divergence'],div)
        if n==12:
            dv,dp=direct12(v);count_direct+=1
            errors['direct12_velocity']=max(errors['direct12_velocity'],float(np.linalg.norm(dv-projected)/denv))
            errors['direct12_pressure']=max(errors['direct12_pressure'],float(np.linalg.norm(dp-pressure)/denp))
        arrays[key]={'eos':eos,'pressure':pressure,'reference':pr}
    for variant in ('equilibrium','corrected'):
        for backend in ('cpu','vulkan'):
            names=[f'{variant}-24-{s}-{backend}' for s in (164,328,656)];den=np.linalg.norm(arrays[names[0]]['reference'])
            for k in ('eos','pressure'):
                for i,(a,b) in enumerate(zip(names,names[1:])):
                    v=float(np.linalg.norm(arrays[a][k]-arrays[b][k])/den)
                    errors['comparisons']=max(errors['comparisons'],abs(v-d['comparisons'][f'{variant}-{backend}-time'][k][i]))
        for n,steps in ((12,41),(24,164),(48,653),(24,328),(24,656)):
            a=arrays[f'{variant}-{n}-{steps}-cpu'];b=arrays[f'{variant}-{n}-{steps}-vulkan'];den=np.linalg.norm(a['reference'])
            for k in ('eos','pressure'):
                v=float(np.linalg.norm(a[k]-b[k])/den)
                errors['comparisons']=max(errors['comparisons'],abs(v-d['comparisons'][f'{variant}-{n}-{steps}-cpu-vulkan'][k]))
    checks={'run_count':len(d['runs'])==20,'direct12_count':count_direct==4,'reference_samples':errors['reference_sample']<=1e-11,
        'metric_reconstruction':max(errors['frozen_metrics'],errors['derived_metrics'],errors['comparisons'])<=1e-10,
        'pressure_equation_and_divergence':max(errors['poisson_residual'],errors['projected_divergence'])<=1e-10,
        'direct_dft_agreement':max(errors['direct12_velocity'],errors['direct12_pressure'])<=1e-10}
    out={'schema':'hemo-mixed-velocity-pressure-audit-v1','passed':all(checks.values()),'checks':checks,'maximum_errors':errors,
        'diagnostic_sha256':sha(REPORT),'audit_source_sha256':sha(__file__),'frozen_campaign_sha256':sha(FROZEN),
        'scope':'independent arithmetic/direct DFT on observed periodic data; original failure unchanged'}
    AUDIT.write_text(json.dumps(out,indent=2,allow_nan=False)+'\n');print(json.dumps(out,indent=2));return 0 if out['passed'] else 1


if __name__=='__main__':raise SystemExit(main())
