#!/usr/bin/env python3
"""Independent geometry, sign-volume and donor-transport reconstruction."""
import hashlib,json,resource,shutil,subprocess,time
from pathlib import Path
import numpy as np
ROOT=Path('data/moving-flux-gross-v2')
def sha(p):return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def main():
    ROOT.mkdir(parents=True,exist_ok=False);start=time.monotonic();binary=ROOT/'moving_flux_gross_fixture';shutil.copy2('target/release/examples/moving_flux_gross_fixture',binary)
    paths=[Path(p) for p in ['Cargo.lock','docs/moving-flux-gross-transport-plan.md','scripts/audit_moving_flux_gross.py','crates/hemo-fields/src/moving_flux.rs','crates/hemo-fields/tests/moving_flux.rs','crates/hemo-fields/examples/moving_flux_gross_fixture.rs']];sources={str(p):sha(p) for p in paths}
    for p in paths:
        dest=ROOT/'sources'/p;dest.parent.mkdir(parents=True,exist_ok=True);shutil.copyfile(p,dest)
    process=subprocess.run([str(binary)],text=True,capture_output=True,check=True,timeout=120);(ROOT/'fixture.json').write_text(process.stdout);(ROOT/'stderr').write_text(process.stderr);f=json.loads(process.stdout)
    pts=np.array(f['points']);p0=pts[:,0,:];p1=pts[:,1,:];d=p1-p0;cells=f['cells'];assert len(f['faces'])==len(f['gross_faces'])==7 and len(cells)==2
    volume=lambda x: abs(float(np.linalg.det((x[1:]-x[0]).T)))/6
    oldvol=np.array([volume(p0[c]) for c in cells]);newvol=np.array([volume(p1[c]) for c in cells]);amount=oldvol*np.array(f['old_scalar']);boundary=0.;outgoing=np.zeros(2);errors=[];pairs=[]
    for i,(face,gross) in enumerate(zip(f['faces'],f['gross_faces'],strict=True)):
        ids=face['vertices'];owner=face['owner'];other=face['neighbour'];op=next(j for j in cells[owner] if j not in ids);p=p0[ids];dx=d[ids]
        cross=np.cross(p[1]-p[0],p[2]-p[0]);orientation=-1. if cross.dot(p0[op]-p[0])>0. else 1.;physical=orientation*cross[2]*.106/2
        def relative(t):
            x=p+dx*t;return physical-orientation*np.dot(dx.mean(axis=0),np.cross(x[1]-x[0],x[2]-x[0]))/2
        # Use alternative three nodes to reconstruct the polynomial independently.
        t=np.array([0.,1/3,1.]);coeff=np.linalg.solve(np.stack([np.ones(3),t,t*t],axis=1),np.array([relative(x) for x in t]));roots=[]
        if abs(coeff[2])>1e-14: roots=np.roots([coeff[2],coeff[1],coeff[0]])
        elif abs(coeff[1])>1e-14: roots=[-coeff[0]/coeff[1]]
        cuts=[0.]+sorted(float(x.real) for x in roots if abs(x.imag)<1e-12 and 0<x.real<1.)+[1.]
        def primitive(x):return coeff[0]*x+coeff[1]*x*x/2+coeff[2]*x*x*x/3
        forward=reverse=0.
        for a,b in zip(cuts,cuts[1:]):
            val=primitive(b)-primitive(a)
            if relative((a+b)/2)>0:forward+=val
            else:reverse-=val
        errors += [abs(gross['outward_m3']-forward),abs(gross['inward_m3']-reverse),abs(forward-reverse-f['ordinary_relative_volume_m3'][i])]
        donor=f['old_scalar'][other] if other is not None else 3.;transfer=forward*f['old_scalar'][owner]-reverse*donor
        errors.append(abs(transfer-gross['scalar_transfer']));amount[owner]-=transfer;outgoing[owner]+=forward
        if other is not None:amount[other]+=transfer;outgoing[other]+=reverse
        else:boundary+=transfer
        pairs.append({'face':i,'outward_m3':forward,'inward_m3':reverse,'scalar_transfer':transfer})
    concentration=amount/newvol;errors.extend(abs(concentration-np.array(f['gross_concentration'])));errors.extend(abs(np.array(f['uniform_concentration'])-3.));errors.append(abs(boundary-f['gross_boundary_amount']));errors.append(abs(amount.sum()-(oldvol*np.array(f['old_scalar'])).sum()+boundary));errors.append(abs(max(outgoing/oldvol)-f['gross_maximum_cfl']))
    assert f['gross_faces'][0]['sign_crossings']==2 and pairs[0]['outward_m3']>0 and pairs[0]['inward_m3']>0 and f['guarded_error'] is not None
    assert max(abs(np.array(f['gross_concentration'])-np.array(f['ordinary_concentration'])))>0.1
    prior=json.loads(Path('docs/evidence/moving-flux-reversal-audit.json').read_text())['fixture_sha256'];prev=subprocess.run(['target/release/examples/moving_flux_reversal_fixture'],capture_output=True,check=True).stdout;(ROOT/'previous-fixture.json').write_bytes(prev);assert hashlib.sha256(prev).hexdigest()==prior
    previous2=json.loads(Path('docs/evidence/moving-cell-flux-audit.json').read_text())['fixture_stdout_sha256'];prev2=subprocess.run(['target/release/examples/moving_flux_fixture'],capture_output=True,check=True).stdout;(ROOT/'six-cell-fixture.json').write_bytes(prev2);assert hashlib.sha256(prev2).hexdigest()==previous2
    maximum=float(max(errors));assert maximum<1e-12 and all(sha(p)==h and sha(ROOT/'sources'/p)==h for p,h in sources.items())
    out={'schema':'moving-flux-gross-audit-v1','passed':True,'binary_sha256':sha(binary),'fixture_sha256':sha(ROOT/'fixture.json'),'selected_source_sha256':sources,'independent_faces':pairs,'maximum_absolute_discrepancy':maximum,'absolute_tolerance':1e-12,'uniform_scalar_preserved':True,'prior_guarded_fixture_bitwise_replay':True,'prior_six_cell_fixture_bitwise_replay':True,'wall_seconds':time.monotonic()-start,'child_max_rss_kib':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,'clinical_validation':False}
    with Path('docs/evidence/moving-flux-gross-audit-v2.json').open('x') as file:json.dump(out,file,indent=2,allow_nan=False);file.write('\n')
    print(json.dumps({'passed':True,'maximum_absolute_discrepancy':maximum,'shared_face':pairs[0],'wall_seconds':out['wall_seconds']}))
if __name__=='__main__':main()
