#!/usr/bin/env python3
"""Audit numerical-translation challenge using saved bytes and direct DFT."""
import hashlib,json
from pathlib import Path
import numpy as np
from direct_mixed_velocity_pressure import direct12
from translated_abc_reference import field,T

ROOT=Path('data/direct-flow-validation/periodic-pressure-translation-v2')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def rel(a,b):return float(np.linalg.norm(a)/np.linalg.norm(b))
def main():
    f=Path('docs/evidence/periodic-pressure-translation-comparison-v2.json'); r=json.loads(f.read_text()); parity=json.loads(Path('docs/evidence/periodic-pressure-translation-parity-v2.json').read_text())
    assert r['passed'] and parity['passed'] and len(parity['runs'])==30 and len(r['translated_abc_replays'])==10
    assert sha(ROOT/'old-periodic-pressure-fixture')==r['old_binary_sha256'] and sha('target/release/examples/periodic_pressure_fixture')==r['new_binary_sha256']==parity['binary_sha256']
    for p,h in r['source_sha256'].items():
        snapshot=ROOT/'prior-periodic-pressure-tests.rs' if p.endswith('/tests/periodic_pressure.rs') else Path(p)
        assert sha(snapshot)==h
    prior=Path('data/direct-flow-validation/translated-abc-pressure-v2');assert sha(prior/'results.json')==r['translated_abc_saved_results_sha256']
    direct=[];q=2*np.pi*(np.arange(12)+.5)/12;z,y,x=np.meshgrid(q,q,q,indexing='ij')
    for row in r['analytical_cases']:
        name=row['case'];amp=row['amplitude_m_s'];drift=np.array(row['drift_m_s']);inp=ROOT/'analytical'/(name+'.f64');assert sha(inp)==row['input_sha256']
        v=np.fromfile(inp,'<f8').reshape(12,12,12,3); original=np.stack([amp*np.sin(x)*np.cos(y),-amp*np.cos(x)*np.sin(y),np.zeros_like(x)],axis=-1)
        assert np.array_equal(v,original+drift)
        exact=1060*amp*amp/4*(np.cos(2*x)+np.cos(2*y));exact-=exact.mean()
        for label in ['old','new']:
            path=ROOT/'analytical'/(name+'-'+label); p=np.fromfile(path/'pressure.f64','<f8').reshape(12,12,12); vel=np.fromfile(path/'velocity.f64','<f8').reshape(12,12,12,3)
            assert sha(path/'pressure.f64')==row['results'][label]['pressure_sha256'] and sha(path/'velocity.f64')==row['results'][label]['velocity_sha256']
            np.testing.assert_allclose(rel(p-exact,exact),row['results'][label]['relative_pressure_error'],rtol=1e-10,atol=1e-15)
        anchor=v[0,0,0]; dv,dp=direct12(v-anchor); npres=np.fromfile(ROOT/'analytical'/(name+'-new')/'pressure.f64','<f8').reshape(12,12,12); nvel=np.fromfile(ROOT/'analytical'/(name+'-new')/'velocity.f64','<f8').reshape(12,12,12,3)
        ep=rel(dp-npres,exact);ev=rel(dv+anchor-nvel,v); assert ep<1e-9 and ev<1e-9
        direct.append({'case':name,'direct_dft_pressure_difference':ep,'direct_dft_velocity_difference':ev})
    for item in r['translated_abc_replays']:
        name=item['name'];n=item['n'];path=ROOT/'translated-replay'/name; orig=prior/name;u,p,_,_=field(n,T)
        assert sha(orig/'velocity.f64')==item['input_sha256'] and sha(path/'pressure.f64')==item['pressure_sha256'] and sha(path/'velocity.f64')==item['velocity_sha256']
        diff=rel(np.fromfile(path/'pressure.f64','<f8')-np.fromfile(orig/'pressure.f64','<f8'),p);dv=rel(np.fromfile(path/'velocity.f64','<f8')-np.fromfile(orig/'projected_velocity.f64','<f8'),u)
        np.testing.assert_allclose([diff,dv],[item['pressure_difference_normalized'],item['velocity_difference_normalized']],rtol=1e-10,atol=1e-15)
    for item in parity['runs']:
        path=Path(parity['run_dir'])/item['key'];assert sha(path/'pressure.f64')==item['pressure_sha256'] and sha(path/'velocity.f64')==item['velocity_sha256'] and item['passed']
    audit={'passed':True,'comparison_sha256':sha(f),'parity_sha256':sha('docs/evidence/periodic-pressure-translation-parity-v2.json'),'direct_dft':direct,'saved_abc_replays':10,'saved_parity_outputs':30,'new_test_source_added_after_runs_sha256':sha('crates/hemo-solver-3d/tests/periodic_pressure.rs'),'historical_test_snapshot_sha256':sha(ROOT/'prior-periodic-pressure-tests.rs'),'clinical_acceptance':False}
    out=Path('docs/evidence/periodic-pressure-translation-audit.json')
    with out.open('x') as file:json.dump(audit,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps(audit,indent=2))
if __name__=='__main__':main()
