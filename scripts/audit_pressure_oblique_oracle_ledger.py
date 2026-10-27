#!/usr/bin/env python3
"""Scalar independent check of compressed saved population and port ledgers."""
import gzip,hashlib,json,math,resource,sys,time
from pathlib import Path
import numpy as np
from audit_sparse_pressure_replay import W
ROOT=Path(__file__).resolve().parents[1]
RUN_HASH='b3d91159f7e6fbef9dd58b9eb4980b40f959891b13e442b86efeacc4b6e4754b'

def sha(p): return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def near(a,b,tol=1e-7): assert abs(float(a)-float(b))<=tol,(a,b,tol)
def main(run_dir,results_path,output):
    start=time.monotonic(); run_dir=Path(run_dir); results_path=Path(results_path); output=Path(output)
    assert sha(run_dir/'run.json')==RUN_HASH
    run=json.loads((run_dir/'run.json').read_text()); data=json.loads(results_path.read_text())
    assert data['input_run_sha256']==RUN_HASH and data['script_sha256']==sha(ROOT/'scripts/pressure_oblique_oracle_ledger.py')
    assert data['plan_sha256']==sha(ROOT/'docs/pressure-oblique-oracle-ledger-plan.md')
    assert sha(ROOT/'scripts/audit_sparse_pressure_replay.py')==run['source_sha256']['scripts/audit_sparse_pressure_replay.py']
    for name,row in run['cases'].items():
        source=ROOT/row['source']; case=run_dir/name
        for filename,digest in row['input_hashes'].items(): assert sha(source/filename)==digest
        assert sha(run_dir/(name+'.stdout'))==row['stdout_sha256']
        report=json.loads((case/'report.json').read_text()); assert report==json.loads((run_dir/(name+'.stdout')).read_text()) and report['completed']
        for filename in ('terminal.f64.gz','ledger.f64.gz'): assert sha(case/filename)==report['outputs'][filename]
        r=json.loads((source/'report.json').read_text()); nx,ny,_=r['dimensions']; h=r['spacing_m']; dt=r['timestep_s']; rho=r['density_kg_m3']; nplane=None
        indices=np.fromfile(source/'indices.u32','<u4'); initial=np.fromfile(source/'initial.f32','<f4').reshape(-1,19)
        with gzip.open(case/'terminal.f64.gz','rb') as f: terminal=np.frombuffer(f.read(),'<f8').reshape(-1,19)
        with gzip.open(case/'ledger.f64.gz','rb') as f: ledger=np.frombuffer(f.read(),'<f8').reshape(-1,3)
        nplane=len(terminal); assert len(indices)==4*nplane and len(initial)==4*nplane and len(ledger)==report['steps_completed']
        svals=[]; selected=[]; central=[]
        for i,index in enumerate(indices):
            ix=int(index)%nx; iy=int(index)//nx%ny
            x=(ix+.5-nx/2+.17)*h; y=(iy+.5-ny/2-.23)*h
            axial=x*r['cos']+y*r['sin']+.008; radial=-x*r['sin']+y*r['cos']+.002
            if 0<axial<.016 and 0<radial<.004:
                svals.append(axial); selected.append(i)
                if .004<=axial<=.012: central.append(i)
        assert len(selected)==data['cases'][name]['original_cells']
        offset=math.fsum(map(float,W))-1; scale=rho*(h/dt)**2/3; count=len(selected)
        initial_g=math.fsum(float(initial[i,q]) for i in selected for q in range(19))/count
        final_g=math.fsum(float(terminal[i%nplane,q]) for i in selected for q in range(19))/count
        p0=(initial_g+offset)*scale; p1=(final_g+offset)*scale
        reference=math.fsum(100*(.008-v) for v in svals)/count
        factor=scale/(count*rho*h**3)
        p1con=-math.fsum(float(v) for v in ledger[:,0])*factor; p2con=-math.fsum(float(v) for v in ledger[:,1])*factor; collision=math.fsum(float(v) for v in ledger[:,2])*factor
        central_errors=[]
        for i in central:
            index=int(indices[i]); ix=index%nx; iy=index//nx%ny; x=(ix+.5-nx/2+.17)*h; y=(iy+.5-ny/2-.23)*h; axial=x*r['cos']+y*r['sin']+.008
            pg=(math.fsum(float(v) for v in terminal[i%nplane])+offset)*scale
            central_errors.append(pg-100*(.008-axial))
        central_mean=math.fsum(central_errors)/len(central_errors)
        result=data['cases'][name]
        for key,value in {'initial_mean_pa':p0,'terminal_mean_pa':p1,'reference_mean_pa':reference,'terminal_global_error_pa':p1-reference,'central_region_mean_error_pa':central_mean,'pressure_change_pa':p1-p0,'inlet_contribution_pa':p1con,'outlet_contribution_pa':p2con,'net_port_contribution_pa':p1con+p2con,'collision_contribution_pa':collision}.items(): near(value,result[key])
        near(p1-p0,p1con+p2con+collision); assert result['relative_mass_residual']<=1e-8
    for case in ('n8-1x','n16-1x','n16-2x','n16-4x'):
        for key,val in data['paired_oracle_minus_baseline'][case].items():near(data['cases'][case+'-oracle'][key]-data['cases'][case+'-baseline'][key],val,1e-12)
    record={'schema':'pressure-oblique-oracle-ledger-audit-v1','status':'passed','results_sha256':sha(results_path),'script_sha256':sha(__file__),'input_run_sha256':RUN_HASH,'checked_cases':len(data['cases']),'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'scope':'Independent terminal geometry, scalar population and whole-ledger sums; does not independently replay intermediate states or prove causation.'}
    assert record['wall_s']<=60 and record['peak_rss_kib']<=1024*1024
    output.write_text(json.dumps(record,indent=2)+'\n');print(json.dumps(record,indent=2))
if __name__=='__main__':main(*sys.argv[1:])
