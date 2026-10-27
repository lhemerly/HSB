#!/usr/bin/env python3
"""Independent scalar-coordinate and normal-equation audit of pressure errors."""
import gzip, hashlib, json, resource, sys, time
from pathlib import Path
import numpy as np
from audit_sparse_pressure_replay import W

ROOT = Path(__file__).resolve().parents[1]
RUN_HASH = 'b3d91159f7e6fbef9dd58b9eb4980b40f959891b13e442b86efeacc4b6e4754b'

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def near(a,b,tol=1e-10):
    assert abs(float(a)-float(b)) <= tol, (a,b,tol)

def main(run_dir, results_path, output):
    start=time.monotonic(); run_dir=Path(run_dir); results_path=Path(results_path); output=Path(output)
    assert sha(run_dir/'run.json')==RUN_HASH
    run=json.loads((run_dir/'run.json').read_text()); results=json.loads(results_path.read_text())
    assert results['run_sha256']==RUN_HASH and len(results['cases'])==8
    assert results['script_sha256']==sha(ROOT/'scripts/pressure_oblique_error_decomposition.py')
    assert results['plan_sha256']==sha(ROOT/'docs/pressure-oblique-error-decomposition-plan.md')
    assert sha(ROOT/'scripts/audit_sparse_pressure_replay.py')==run['source_sha256']['scripts/audit_sparse_pressure_replay.py']
    comparisons={}
    for name, row in run['cases'].items():
        source=ROOT/row['source']; case=run_dir/name
        for filename,digest in row['input_hashes'].items(): assert sha(source/filename)==digest
        assert sha(run_dir/(name+'.stdout'))==row['stdout_sha256']
        rec=json.loads((run_dir/(name+'.stdout')).read_text())
        assert rec==json.loads((case/'report.json').read_text()) and rec['completed']
        assert sha(case/'terminal.f64.gz')==rec['outputs']['terminal.f64.gz']==results['cases'][name]['terminal_sha256']
        info=json.loads((source/'report.json').read_text()); nx,ny,_=info['dimensions']; h=info['spacing_m']; c=info['cos']; s=info['sin']; dt=info['timestep_s']; rho0=1060.; length=.016; height=.004
        indices=np.fromfile(source/'indices.u32','<u4')
        with gzip.open(case/'terminal.f64.gz','rb') as f: state=np.frombuffer(f.read(),'<f8').reshape(-1,19)
        assert len(indices)==4*len(state); indices=indices[:len(state)]
        pressure=[]; ref=[]; xs=[]; ys=[]
        for index,pop in zip(indices,state):
            ix=int(index)%nx; iy=int(index)//nx%ny
            x=(ix+.5-nx/2+.17)*h; y=(iy+.5-ny/2-.23)*h
            axial=x*c+y*s+length/2; normal=-x*s+y*c+height/2
            if not (0<axial<length and 0<normal<height and .25*length<=axial<=.75*length): continue
            density=0.
            for q in range(19): density+=float(pop[q])+float(W[q])
            p=(density*rho0-rho0)*(h/dt)**2/3
            pressure.append(p); ref.append(100*(length/2-axial)); xs.append(axial); ys.append(normal)
        p=np.asarray(pressure); ref=np.asarray(ref); x=np.asarray(xs); y=np.asarray(ys); err=p-ref; n=len(err)
        expected=results['cases'][name]; assert n*4==expected['sample_count'] and n>3
        residual=float(err@err); denom=float(ref@ref); mean=float(sum(err)/n)
        xc=x-float(sum(x)/n); yc=y-float(sum(y)/n)
        # Normalize coordinates for the direct normal equations; no Gram-Schmidt in fit.
        design=np.stack([np.ones(n),xc/length,yc/height],axis=1)
        coef=np.linalg.solve(design.T@design,design.T@err)
        a=float(coef[1]/length); b=float(coef[2]/height)
        projection=float(xc@yc/(xc@xc)); a_orth=a+b*projection
        residual_vec=err-design@coef; v2=yc-projection*xc
        shares={'constant':n*mean**2/residual,'streamwise':a_orth**2*float(xc@xc)/residual,'wall_normal':b**2*float(v2@v2)/residual,'remainder':float(residual_vec@residual_vec)/residual}
        near(sum(shares.values()),1.,1e-12)
        near(np.sqrt(residual/denom),expected['original_relative_l2'],1e-12)
        near(np.sqrt(float((err-mean)@(err-mean))/denom),expected['mean_removed_relative_l2'],1e-12)
        near(mean,expected['mean_offset_pa']); near(a_orth,expected['streamwise_orthogonal_coefficient_pa_m']); near(b,expected['wall_normal_orthogonal_coefficient_pa_m'])
        for key,val in shares.items(): near(val,expected['squared_error_shares'][key],1e-12)
        for label,v,lo,hi in [('streamwise',x,.25*length,.75*length),('wall_normal',y,0.,height)]:
            for i in range(4):
                members=[float(z) for z,t in zip(err,v) if lo+(hi-lo)*i/4<=t and (t<lo+(hi-lo)*(i+1)/4 if i<3 else t<=hi)]
                given=expected['bins'][label][i]; assert 4*len(members)==given['count'] and members
                near(np.sqrt(sum(z*z for z in members)/len(members)),given['rms_pa'])
        comparisons[name]={'samples_one_plane':n,'all_checks':'passed'}
    record={'schema':'pressure-oblique-error-decomposition-audit-v1','status':'passed','run_sha256':RUN_HASH,'results_sha256':sha(results_path),'script_sha256':sha(__file__),'cases':comparisons,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scope':'Independent terminal-state geometry and linear-algebra audit; not full-history or physical validation.'}
    assert record['wall_s']<=60 and record['peak_rss_kib']<=1024*1024
    output.write_text(json.dumps(record,indent=2)+'\n'); print(json.dumps(record,indent=2))
if __name__=='__main__': main(*sys.argv[1:])
