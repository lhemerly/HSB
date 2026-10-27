#!/usr/bin/env python3
"""Descriptive pressure error decomposition on frozen oblique development states."""
import gzip, hashlib, json, resource, sys, time
from pathlib import Path
import numpy as np
from audit_fractional_angle_holdout import geometric_reference, L, H, RHO, G
from audit_sparse_pressure_vulkan import field

ROOT = Path(__file__).resolve().parents[1]
RUN_HASH = 'b3d91159f7e6fbef9dd58b9eb4980b40f959891b13e442b86efeacc4b6e4754b'

def sha(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def main(run_dir, output):
    start = time.monotonic()
    run_dir, output = Path(run_dir), Path(output)
    assert sha(run_dir/'run.json') == RUN_HASH
    manifest = json.loads((run_dir/'run.json').read_text())
    assert len(manifest['cases']) == 8
    for name in ('scripts/audit_fractional_angle_holdout.py', 'scripts/audit_sparse_pressure_vulkan.py', 'scripts/audit_sparse_pressure_replay.py'):
        assert sha(ROOT/name) == manifest['source_sha256'][name]
    results = {}
    for key, meta in manifest['cases'].items():
        assert meta['exit_code'] == 0 and not meta['timeout'] and not meta['rss_exceeded']
        source = ROOT/meta['source']
        for name, digest in meta['input_hashes'].items():
            assert sha(source/name) == digest
        assert sha(run_dir/(key+'.stdout')) == meta['stdout_sha256']
        case = run_dir/key
        report = json.loads((case/'report.json').read_text())
        assert report == json.loads((run_dir/(key+'.stdout')).read_text())
        assert report['completed'] and report['outputs']['terminal.f64.gz'] == sha(case/'terminal.f64.gz')
        r = json.loads((source/'report.json').read_text())
        idx = np.fromfile(source/'indices.u32', '<u4')
        with gzip.open(case/'terminal.f64.gz', 'rb') as f:
            terminal = np.frombuffer(f.read(), '<f8').reshape(-1, 19)
        assert len(idx) == 4*len(terminal)
        rho, _ = field(np.tile(terminal, (4, 1)), r)
        original, _, _, _, s, wall = geometric_reference(r)
        chosen = original[idx] & (s[idx] >= .25*L) & (s[idx] <= .75*L)
        stream, transverse = s[idx][chosen], wall[idx][chosen]
        pressure = (rho[chosen]-RHO)*(r['spacing_m']/r['timestep_s'])**2/3
        reference = G*(L/2-stream)
        err = pressure-reference
        assert np.isfinite(err).all() and len(err) > 3
        rel = np.linalg.norm(err)/np.linalg.norm(reference)
        assert abs(rel-report['reference_errors']['pressure_error']) < 1e-12
        x = stream-stream.mean(); y = transverse-transverse.mean()
        xnorm = x@x; assert xnorm > 0
        y -= x*(x@y)/xnorm
        ynorm = y@y; assert ynorm > 0
        mean = float(err.mean()); ax = float(x@err/xnorm); ay = float(y@err/ynorm)
        terms = [np.full_like(err, mean), ax*x, ay*y]
        rest = err-sum(terms)
        total = float(err@err); assert total > 0
        shares = [float(z@z/total) for z in (*terms, rest)]
        assert abs(sum(shares)-1) < 1e-12
        bins = {}
        for label, values, lo, hi in [('streamwise',stream,.25*L,.75*L),('wall_normal',transverse,0.,H)]:
            out=[]
            for i in range(4):
                mask=(values >= lo+(hi-lo)*i/4) & (values < lo+(hi-lo)*(i+1)/4 if i < 3 else values <= hi)
                assert mask.any()
                out.append({'count':int(mask.sum()), 'rms_pa':float(np.sqrt(np.mean(err[mask]**2)))})
            bins[label]=out
        results[key] = {'sample_count':len(err), 'original_relative_l2':float(rel), 'mean_removed_relative_l2':float(np.linalg.norm(err-mean)/np.linalg.norm(reference)), 'mean_offset_pa':mean, 'streamwise_orthogonal_coefficient_pa_m':ax, 'wall_normal_orthogonal_coefficient_pa_m':ay, 'squared_error_shares':dict(zip(('constant','streamwise','wall_normal','remainder'),shares)), 'bins':bins, 'terminal_sha256':sha(case/'terminal.f64.gz')}
    result={'schema':'pressure-oblique-error-decomposition-v1','run_sha256':RUN_HASH,'plan_sha256':sha(ROOT/'docs/pressure-oblique-error-decomposition-plan.md'),'script_sha256':sha(__file__),'cases':results,'wall_s':time.monotonic()-start,'peak_rss_kib':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,'clinical_validation':False}
    assert result['wall_s'] <= 60 and result['peak_rss_kib'] <= 1024*1024
    output.write_text(json.dumps(result,indent=2,allow_nan=False)+'\n')
    print(json.dumps({k:{'original':v['original_relative_l2'],'mean_removed':v['mean_removed_relative_l2'],'shares':v['squared_error_shares']} for k,v in results.items()},indent=2))

if __name__=='__main__':
    main(*sys.argv[1:])
