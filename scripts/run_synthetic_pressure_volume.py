#!/usr/bin/env python3
"""Run and audit the predeclared pressure-volume diagnostic on saved toy data."""
import hashlib, json, math, resource, shutil, subprocess, time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / 'data/synthetic-pressure-volume-v1'
OLD = ROOT / 'data/synthetic-pulmonary-uncertainty-v1'
AUDIT = ROOT / 'data/synthetic-pulmonary-uncertainty-audit-v1'
SELECTION = ROOT / 'examples/synthetic-circuit-pressure-volume.json'

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def pressure(t, volume_ml, rv):
    phase = (t / .8) % 1.
    def elastance(lo, hi):
        return lo + (hi-lo) * (math.sin(math.pi*phase/.4)**2 if phase < .4 else 0.)
    return [elastance(.06, 2.)*(volume_ml[0]-10.),
            elastance(.03, .8*rv)*(volume_ml[4]-10.)]

def pv(times, volumes, rv, chamber, stride=1):
    ids = list(range(0, len(times), stride))
    assert ids[-1] == len(times)-1
    p = [pressure(times[i], volumes[i], rv)[chamber] * 133.322387415 for i in ids]
    v = [volumes[i][(0,4)[chamber]] * 1e-6 for i in ids]
    return -math.fsum((p[i]+p[i+1])*.5*(v[i+1]-v[i]) for i in range(len(p)-1))

def fraction(a, b, absolute=1e-4, relative=.01):
    return abs(a-b)/(absolute+relative*max(abs(a),abs(b)))

def main():
    start = time.monotonic()
    OUT.mkdir()
    shutil.copy2(ROOT/'target/debug/hemo-research', OUT/'hemo-research')
    sources = [Path('crates/hemo-solver-0d/src/circuit/pressure_volume.rs'),
               Path('crates/hemo-research/src/sensitivity.rs'),
               Path('crates/hemo-research/tests/sensitivity.rs'),
               Path('crates/hemo-solver-0d/tests/pressure_volume.rs'),
               Path('examples/synthetic-circuit-pressure-volume.json'),
               Path('docs/synthetic-pressure-volume-plan.md'),
               Path('scripts/run_synthetic_pressure_volume.py')]
    source_hash = {}
    for source in sources:
        dst = OUT/'sources'/source
        dst.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(ROOT/source, dst)
        source_hash[str(source)] = sha(dst)
    commands = {}
    outputs = {}
    for setting in ('standard', 'refined'):
        cmd = [str(OUT/'hemo-research'), 'sensitivity', str(OLD/(setting+'-bundle')),
               str(SELECTION), str(OUT/(setting+'-pv.json'))]
        before = time.monotonic()
        result = subprocess.run(cmd, capture_output=True, text=True, timeout=120)
        commands[setting] = {'exit_code': result.returncode, 'stdout': result.stdout,
                             'stderr': result.stderr, 'wall_s': time.monotonic()-before}
        if result.returncode != 0:
            raise RuntimeError(f'{setting} sensitivity failed: {result.stderr}')
        outputs[setting] = json.loads((OUT/(setting+'-pv.json')).read_text())
        assert [c['candidate_id'] for c in outputs[setting]['candidates']] == ['partial', 'closed']
        assert outputs[setting]['provenance']['selection_sha256'] == sha(SELECTION)
    prior = json.loads((AUDIT/'audit.json').read_text())
    original_run = json.loads((OLD/'run.json').read_text())
    inputs_ok = (prior['passed'] and prior['run_sha256'] == sha(OLD/'run.json')
                 and prior['audit_script_sha256'] == sha(AUDIT/'audit-script.py'))
    inputs_ok &= all(sha(OLD/'sources'/p) == h for p,h in original_run['source_sha256'].items())
    inputs_ok &= sha(OLD/'hemo-research') == original_run['binary_sha256']
    for setting in ('standard', 'refined'):
        inputs_ok &= all(sha(OLD/(setting+'-bundle')/p) == h
                         for p,h in original_run['runs'][setting]['files'].items())
    references = {(r['scenario'],r['candidate']): r for r in prior['runs']}
    reports = {s: json.loads((OLD/(s+'-bundle')/'report.json').read_text()) for s in outputs}
    rows = []
    for si, scenario in enumerate(reports['standard']['scenarios']):
        sid = scenario['scenario_id']
        rv = {'r05':.5, 'r1':1., 'r15':1.5}[sid.split('_')[1]]
        for state in ('baseline','partial','closed'):
            prior_row = references[(sid,state)]
            ref_path = AUDIT/'references'/(sid+'-'+state+'.json')
            inputs_ok &= sha(ref_path) == prior_row['metrics']['reference_sha256']
            ref = json.loads(ref_path.read_text())
            times = ref['time_s'][200:]
            outcomes = {}
            for setting in outputs:
                s = reports[setting]['scenarios'][si]
                run = s['baseline'] if state == 'baseline' else next(c['outcome'] for c in s['candidates'] if c['candidate_id'] == state)
                assert s['scenario_id'] == sid and run['status'] == 'passed_numerical_checks'
                tr = run['data']['trajectory']
                assert len(tr['times_seconds']) == 402
                assert max(abs(a-b) for a,b in zip(times,tr['times_seconds'][201:])) < 1e-10
                outcomes[setting] = [[v*1e6 for v in row] for row in tr['volumes_m3'][201:]]
            for chamber in range(2):
                vals = {setting: pv(times, volumes, rv, chamber) for setting, volumes in outcomes.items()}
                coarse = pv(times, outcomes['standard'], rv, chamber, 2)
                ref_coarse = pv(times, ref['step_0_0005_ml'][200:], rv, chamber)
                ref_fine = pv(times, ref['step_0_00025_ml'][200:], rv, chamber)
                reconstruction = []
                for setting in outputs:
                    metric = outputs[setting]['candidates'][0 if state in ('baseline','partial') else 1]['metrics'][chamber]
                    pair = metric['scenario_pairs'][si]
                    implementation = pair['baseline' if state == 'baseline' else 'candidate']
                    reconstruction.append(fraction(vals[setting],implementation,1e-10,1e-10))
                checks = {'reconstruction': max(reconstruction),
                          'integrator_refinement': fraction(vals['standard'],vals['refined']),
                          'sampling_100_vs_200': fraction(coarse,vals['standard']),
                          'reference_step_refinement': fraction(ref_coarse,ref_fine),
                          'reference_agreement': fraction(vals['standard'],ref_fine)}
                dv = (outcomes['standard'][-1][(0,4)[chamber]]-outcomes['standard'][0][(0,4)[chamber]])*1e-6
                rows.append({'scenario':sid,'state':state,'chamber':('lv','rv')[chamber],
                             'standard_j':vals['standard'],'refined_j':vals['refined'],
                             'reference_j':ref_fine,'volume_change_m3':dv,
                             'fractions':checks,'passed':prior_row['passed'] and all(x<=1. for x in checks.values())})
    result = {'schema':'synthetic-pressure-volume-v1','plan_sha256':sha(ROOT/'docs/synthetic-pressure-volume-plan.md'),
              'binary_sha256':sha(OUT/'hemo-research'),'source_sha256':source_hash,
              'prior_audit_sha256':sha(AUDIT/'audit.json'), 'input_archives_verified':bool(inputs_ok),
              'commands':commands, 'outputs_sha256':{s:sha(OUT/(s+'-pv.json')) for s in outputs},
              'rows':rows, 'clinical_acceptance':False,'wall_s':time.monotonic()-start,
              'peak_rss_kib_self':resource.getrusage(resource.RUSAGE_SELF).ru_maxrss,
              'peak_rss_kib_children':resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss,
              'passed':bool(inputs_ok and len(rows)==54 and all(r['passed'] for r in rows))}
    (OUT/'audit.json').write_text(json.dumps(result, indent=2, allow_nan=False)+'\n')
    print(json.dumps({'passed':result['passed'],'rows':len(rows),
                      'failed':[(r['scenario'],r['state'],r['chamber']) for r in rows if not r['passed']],
                      'wall_s':result['wall_s']}))

if __name__ == '__main__':
    main()
