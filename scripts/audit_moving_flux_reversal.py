#!/usr/bin/env python3
"""Independent geometry and scalar audit of constant-flux reversal fixture."""
import hashlib,json,resource,shutil,subprocess,time
from pathlib import Path
import numpy as np
ROOT=Path('data/moving-flux-reversal-v1')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    ROOT.mkdir(parents=True,exist_ok=False);start=time.monotonic();binary=ROOT/'moving_flux_reversal_fixture';shutil.copy2('target/release/examples/moving_flux_reversal_fixture',binary)
    sources=[Path(p) for p in ['Cargo.lock','docs/moving-flux-reversal-plan.md','scripts/audit_moving_flux_reversal.py','crates/hemo-fields/src/moving_flux.rs','crates/hemo-fields/tests/moving_flux.rs','crates/hemo-fields/examples/moving_flux_reversal_fixture.rs']];source_sha={str(p):sha(p) for p in sources}
    for p in sources:
        dest=ROOT/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    process=subprocess.run([str(binary)],text=True,capture_output=True,timeout=120,check=True);(ROOT/'fixture.json').write_text(process.stdout);(ROOT/'fixture.stderr').write_text(process.stderr);f=json.loads(process.stdout)
    pts=np.array(f['points']);original=pts[:,0,:];end=pts[:,1,:];delta=end-original;cells=f['cells'];assert len(cells)==2 and len(f['faces'])==7 and f['duration_s']==1.
    errors=[];crossing=[];physical_balance=np.zeros(2); boundary_amount=0.;amount=np.array([1.,2.])/6.
    for i,face in enumerate(f['faces']):
        ids=face['vertices'];owner=face['owner'];other=face['neighbour']; opposite=next(v for v in cells[owner] if v not in ids)
        p=original[ids];d=delta[ids];normal=np.cross(p[1]-p[0],p[2]-p[0]);sign=-1. if normal.dot(original[opposite]-p[0])>0. else 1.;q=sign*normal[2]*.106/2
        errors.append(abs(q-face['physical_volume_m3']));physical_balance[owner]+=q
        if other is not None:physical_balance[other]-=q
        def mesh_at(t):
            x=p+d*t;return sign*np.dot(d.mean(axis=0),np.cross(x[1]-x[0],x[2]-x[0]))/2
        # Fit a quadratic from 0, 1/3, 1 rather than the implementation's midpoint samples.
        nodes=np.array([0.,1./3.,1.]);coeff=np.linalg.solve(np.stack([np.ones(3),nodes,nodes**2],axis=1),np.array([q-mesh_at(t) for t in nodes]));candidates=[0.,1.]
        if coeff[2]!=0:
            critical=-coeff[1]/(2*coeff[2]);
            if 0<critical<1:candidates.append(critical)
        extrema=[coeff[0]+coeff[1]*t+coeff[2]*t*t for t in candidates];lo=min(extrema);hi=max(extrema)
        errors.extend([abs(lo-face['minimum_m3_per_step']),abs(hi-face['maximum_m3_per_step'])]);
        if lo<0<hi:crossing.append(i)
        # Independently integrate the mesh flux using two-point Gaussian quadrature.
        integral=(mesh_at(.5-.5/np.sqrt(3))+mesh_at(.5+.5/np.sqrt(3)))/2
        errors.append(abs(integral-face['swept_volume_m3']));relative=q-integral;errors.append(abs(relative-f['ordinary_relative_volume_m3'][i]))
        donor=f['old_scalar'][owner] if relative>=0 else (f['old_scalar'][other] if other is not None else 3.)
        transfer=relative*donor;amount[owner]-=transfer
        if other is not None:amount[other]+=transfer
        else:boundary_amount+=transfer
    assert len(crossing)>=1 and 0 in crossing and f['guarded_error']=='invalid input: relative face flux reverses within step'
    errors.extend(abs(physical_balance));errors.extend(abs(amount/(1/6)-np.array(f['ordinary_concentration'])));errors.append(abs(sum(amount)-.5+boundary_amount))
    old_hash=json.loads(Path('docs/evidence/moving-cell-flux-audit.json').read_text())['fixture_stdout_sha256'];old=subprocess.run(['target/release/examples/moving_flux_fixture'],capture_output=True,check=True);(ROOT/'prior-fixture.json').write_bytes(old.stdout);assert hashlib.sha256(old.stdout).hexdigest()==old_hash
    maximum=float(max(errors));assert maximum<=1e-12 and all(sha(p)==h and sha(ROOT/'sources'/p)==h for p,h in source_sha.items())
    usage=resource.getrusage(resource.RUSAGE_CHILDREN);report={'schema':'moving-flux-reversal-audit-v1','passed':True,'binary_sha256':sha(binary),'fixture_sha256':sha(ROOT/'fixture.json'),'selected_source_sha256':source_sha,'faces':len(f['faces']),'crossing_faces':crossing,'shared_face_range_m3_per_step':[f['faces'][0]['minimum_m3_per_step'],f['faces'][0]['maximum_m3_per_step']],'ordinary_net_m3':f['ordinary_relative_volume_m3'][0],'ordinary_step_accepted':True,'guarded_step_rejected':True,'maximum_independent_error':maximum,'tolerance':1e-12,'prior_fixture_bitwise_replay':True,'prior_fixture_sha256':old_hash,'wall_seconds':time.monotonic()-start,'child_max_rss_kib':usage.ru_maxrss,'clinical_validation':False}
    with Path('docs/evidence/moving-flux-reversal-audit.json').open('x') as file:json.dump(report,file,indent=2);file.write('\n')
    print(json.dumps(report,indent=2))
if __name__=='__main__':main()
