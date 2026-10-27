#!/usr/bin/env python3
"""Post-hoc mass-ledger pressure histories for frozen N=16 controls."""
import hashlib, json, math, resource, shutil, struct, sys, time
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT/'data/direct-flow-validation'
OUT = DATA/'pressure-ledger-transient-v2'
ARCHIVES = {
    'aligned': ('aligned-pressure-timestep-control-v1', 'aligned-pressure-timestep-control-audit-v2'),
    'oblique1': ('fractional-angle-holdout-v1', 'fractional-angle-holdout-audit-v1'),
    'oblique': ('fractional-angle-timestep-v1', 'fractional-angle-timestep-audit-v1'),
}

def sha(p):
    h = hashlib.sha256()
    with p.open('rb') as f:
        for b in iter(lambda: f.read(1024*1024), b''):
            h.update(b)
    return h.hexdigest()

def fit(t, y, period):
    # Unit-scale time avoids a badly conditioned column for this short record.
    x = t/t[-1]
    trend = np.column_stack((np.ones_like(t), x))
    full = np.column_stack((trend, np.sin(2*math.pi*t/period), np.cos(2*math.pi*t/period)))
    coef = np.linalg.lstsq(full, y, rcond=None)[0]
    trend_coef = np.linalg.lstsq(trend, y, rcond=None)[0]
    baseline = float(np.linalg.norm(y-y.mean()))
    return {'trend_only_residual_fraction': float(np.linalg.norm(y-trend@trend_coef)/baseline) if baseline else None,
            'full_residual_fraction': float(np.linalg.norm(y-full@coef)/baseline) if baseline else None,
            'sinusoid_amplitude_pa': float(math.hypot(coef[2],coef[3])),
            'trend_change_pa': float(coef[1])}

def independent_at(p, keep, index, scale, mass_scale, events, step):
    # Deliberately independent raw decoding and scalar compensated summation.
    raw = (p/'initial.f32').read_bytes()
    vals = struct.iter_unpack('<f', raw)
    initial = math.fsum(value[0] for j,value in enumerate(vals) if keep[j//19])
    impulses = [math.fsum(e['collision_mass_change_kg']-sum(q['outward_mass_kg'] for q in e['ports'])
                          for e in events[:step]) / mass_scale]
    return scale * math.fsum([initial,*impulses])/len(index)

def main():
    start=time.monotonic()
    OUT.mkdir()
    sourcefiles = ['docs/pressure-ledger-transient-plan.md','scripts/analyze_pressure_ledger_transient.py']
    sources = {}
    for file in sourcefiles:
        dst=OUT/'sources'/file; dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copyfile(ROOT/file,dst); sources[file]=sha(dst)
    archive_data={}
    for key,(run_dir,audit_dir) in ARCHIVES.items():
        base=DATA/run_dir; run_path=base/'run.json'; audit_path=DATA/audit_dir/'audit.json'
        run=json.loads(run_path.read_text()); audit=json.loads(audit_path.read_text())
        assert audit['status']=='failed' and audit['audit_integrity']=='passed'
        assert audit['run_sha256']==sha(run_path)
        archive_data[key]={'base':base,'run':run,'run_sha256':sha(run_path),'audit_sha256':sha(audit_path)}
    rows=[]; histories={}; hashes={}
    for geometry in ('aligned','oblique'):
        for factor in (1,2,4):
            for backend in ('cpu','vulkan'):
                key='aligned' if geometry=='aligned' else ('oblique1' if factor==1 else 'oblique')
                archive=archive_data[key]; base=archive['base']
                name=(f'fractional-16-{factor}x-{backend}' if key!='oblique1' else f'fractional-16-{backend}')
                p=base/name; record=archive['run']['runs'][name]
                assert record['exit_code']==0 and not record['timeout'] and not record['rss_exceeded']
                for file in ('report.json','indices.u32','nodes.u32','original.u8','initial.f32','final.f32'):
                    digest=sha(p/file); assert digest==record['outputs'][file]
                    hashes[f'{key}/{name}/{file}']=digest
                r=json.loads((p/'report.json').read_text()); events=r['full']['exchanges']
                steps=r['steps']; dt=r['timestep_s']; n=r['fluid_cells']
                assert len(events)==steps and len(r['ports'])==2 and all([z['port_id'] for z in e['ports']]==r['ports'] for e in events)
                assert abs(events[0]['end_time_s']-dt)<1e-12 and abs(events[-1]['end_time_s']-steps*dt)<1e-10
                indices=np.fromfile(p/'indices.u32','<u4'); nodes=np.fromfile(p/'nodes.u32','<u4').reshape(-1,3)
                original=np.fromfile(p/'original.u8','u1'); keep=original[indices].astype(bool)
                assert len(indices)==n and int(keep.sum())==r['original_fluid_cells']
                assert len(nodes)==r['node_count'] and set(indices[~keep])==set(nodes[:,0])
                assert len(set(indices))==len(indices) and len(indices[keep])>0
                a=np.fromfile(p/'initial.f32','<f4').reshape(n,19)[keep].astype(np.float64)
                b=np.fromfile(p/'final.f32','<f4').reshape(n,19)[keep].astype(np.float64)
                scale=r['density_kg_m3']*(r['spacing_m']/dt)**2/3
                mass_scale=r['density_kg_m3']*r['spacing_m']**3
                count=int(keep.sum()); initial=float(a.sum(dtype=np.float64))*scale/count
                final=float(b.sum(dtype=np.float64))*scale/count
                per_port=np.array([[z['outward_mass_kg'] for z in e['ports']] for e in events])
                collision=np.array([e['collision_mass_change_kg'] for e in events])
                coeff=scale/(count*mass_scale)
                ports=np.vstack((np.zeros(2),np.cumsum(-per_port,axis=0)*coeff))
                coll=np.r_[0.,np.cumsum(collision)*coeff]
                pressure=initial+ports.sum(axis=1)+coll
                times=np.arange(steps+1)*dt
                checks=[0,1,steps//4,steps//2,steps]
                independent=[independent_at(p,keep,indices[keep],scale,mass_scale,events,i) for i in checks]
                reconstruction_error=float(max(abs(pressure[i]-v) for i,v in zip(checks,independent)))
                endpoint_error=abs(float(pressure[-1])-final)
                sound=r['spacing_m']/(math.sqrt(3)*dt); period=2*r['length_m']/sound
                row={'geometry':geometry,'factor':factor,'backend':backend,'steps':steps,
                     'initial_mean_pa':initial,'final_mean_pa':final,'mean_change_pa':final-initial,
                     'endpoint_ledger_error_pa':endpoint_error,'independent_sample_error_pa':reconstruction_error,
                     'cumulative_port_pa':ports[-1].tolist(),'cumulative_collision_pa':float(coll[-1]),
                     'sound_speed_m_s':sound,'one_dimensional_period_s':period,
                     'heuristic_fit':fit(times,pressure,period),
                     'integrity_passed': bool(endpoint_error<=1e-4 and reconstruction_error<=1e-8)}
                rows.append(row); histories[(geometry,factor,backend)]=(times,pressure,ports,coll)
    parity=[]
    for geometry in ('aligned','oblique'):
        for factor in (1,2,4):
            cpu=histories[(geometry,factor,'cpu')]; gpu=histories[(geometry,factor,'vulkan')]
            assert np.array_equal(cpu[0],gpu[0])
            error=float(np.max(np.abs(cpu[1]-gpu[1])))
            parity.append({'geometry':geometry,'factor':factor,'max_pressure_difference_pa':error,'passed':error<=.001})
    trace={f'{g}-{f}x-{b}':{'time_s':t.tolist(),'mean_pressure_pa':p.tolist(),
                            'port1_contribution_pa':q[:,0].tolist(),'port2_contribution_pa':q[:,1].tolist(),
                            'collision_contribution_pa':c.tolist()}
           for (g,f,b),(t,p,q,c) in histories.items()}
    (OUT/'histories.json').write_text(json.dumps(trace,separators=(',',':'),allow_nan=False)+'\n')
    result={'schema':'pressure-ledger-transient-v1','source_sha256':sources,
            'archives':{k:{'run_sha256':a['run_sha256'],'audit_sha256':a['audit_sha256']} for k,a in archive_data.items()},
            'input_artifact_sha256':hashes,'python_executable':sys.executable,'python_version':sys.version,
            'history_sha256':sha(OUT/'histories.json'),'rows':rows,'parity':parity,
            'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
            'integrity_passed':all(r['integrity_passed'] for r in rows) and all(p['passed'] for p in parity),
            'clinical_validation':False}
    (OUT/'results.json').write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({'integrity_passed':result['integrity_passed'],'wall_s':result['wall_s'],
                      'failed_rows':[(r['geometry'],r['factor'],r['backend']) for r in rows if not r['integrity_passed']],
                      'failed_parity':[p for p in parity if not p['passed']]}))

if __name__=='__main__':
    main()
