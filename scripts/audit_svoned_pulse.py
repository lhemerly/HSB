#!/usr/bin/env python3
"""Audit a pinned synthetic initially resting 1D tube/RCR pulse comparison."""
import json
import math
import re
import sys
from pathlib import Path


def matrix(path, nodes):
    rows = [[float(value) for value in line.split()] for line in path.read_text().splitlines() if line.strip()]
    if len(rows) != nodes or any(len(row) != 21 for row in rows):
        raise ValueError(f'{path.name} must have the expected node count and 21 states')
    if not all(math.isfinite(x) for row in rows for x in row):
        raise ValueError(f'{path.name} contains non-finite values')
    return rows


def audit(native_dir, heart_file, cells=50, steps=200):
    if steps not in (200, 400, 800, 1600, 3200, 6400, 12800, 25600):
        raise ValueError("step count is not a declared control")
    if cells not in (50, 100, 200, 400, 800):
        raise ValueError("cell count must be 50, 100, 200, 400 or 800")
    log = (native_dir / 'oned.log').read_text()
    times = [float(x) for x in re.findall(r'^\s*Time = ([0-9.eE+-]+), Mass =', log, re.MULTILINE)]
    bad = re.search(r'newton not converged|\berror\s*:|\bnan\b|terminated\.', log, re.IGNORECASE)
    checks = {'native_solver': len(times) == steps and all(abs(t - (i+1)*0.1/steps) <= max(5.1e-6*(i+1)*0.1/steps, 1e-12) and (i == 0 or t > times[i-1]) for i, t in enumerate(times)) and 'Completed!' in log and bad is None}
    prefix = native_dir / 'results_pulse_seg0_'
    field = lambda name: matrix(Path(str(prefix) + name + '.dat'), cells + 1)
    p, q, area = field('pressure'), field('flow'), field('area')
    h = json.loads(heart_file.read_text())
    samples = h['samples']
    if len(samples) != 21 or any(len(sample['cells']) != cells for sample in samples):
        raise ValueError('Heart must report 21 samples with the expected cell count')
    all_values = [sample[k] for sample in samples for k in ('time_s', 'outlet_flow_m3_s', 'outlet_pressure_pa', 'capacitor_pressure_pa')]
    all_values += [c[k] for sample in samples for c in sample['cells'] for k in ('area_m2','flow_m3_s','pressure_pa')]
    if not all(math.isfinite(x) for x in all_values) or not math.isfinite(h['sum_absolute_volume_balance_m3']):
        raise ValueError('non-finite Heart values')
    checks['sample_times'] = all(abs(s['time_s'] - 0.005*j) < 1e-12 for j,s in enumerate(samples))
    checks['positive_areas'] = all(x > 0 for row in area for x in row) and all(c['area_m2'] > 0 for s in samples for c in s['cells'])
    checks['rest_initial'] = all(abs(q[i][0]) < 1e-12 and abs(p[i][0] * 0.1) < 1e-9 and abs(area[i][0] - 1.) < 1e-12 for i in range(cells + 1)) and all(abs(c['flow_m3_s']) < 1e-18 and abs(c['area_m2']-1e-4)<1e-16 and abs(c['pressure_pa'])<1e-10 for c in samples[0]['cells']) and abs(samples[0]['capacitor_pressure_pa'])<1e-12
    inlet_error = max(abs(q[0][j] - 0.5*max(0.,1.-abs((0.005*j-0.05)/0.05))) / 0.5 for j in range(21))
    checks['native_inlet'] = inlet_error < 1e-5
    checks['heart_balance'] = 0 <= h['sum_absolute_volume_balance_m3'] < 1e-13 and isinstance(h['accepted_steps'], int) and not isinstance(h['accepted_steps'], bool) and h['accepted_steps'] > 0
    per_time = []
    wall_residual = 0.
    for j,s in enumerate(samples):
        for i in range(cells + 1):
            # native area cm², native pressure dyn/cm²; convert to SI.
            reconstructed = (4e5/3)*(1.-math.sqrt(1./area[i][j]))
            wall_residual=max(wall_residual,abs(p[i][j]*0.1-reconstructed))
        pressure = max(abs(c['pressure_pa'] - 0.05*(p[i][j]+p[i+1][j])) / 10. for i,c in enumerate(s['cells']))
        flow = max(abs(c['flow_m3_s'] - 0.5e-6*(q[i][j]+q[i+1][j])) / 5e-7 for i,c in enumerate(s['cells']))
        per_time.append({'time_s':s['time_s'],'pressure_max_fixed_scale':pressure,'flow_max_fixed_scale':flow})
    max_p=max(row['pressure_max_fixed_scale'] for row in per_time)
    max_q=max(row['flow_max_fixed_scale'] for row in per_time)
    checks['pressure_profile'] = max_p < 0.05
    checks['flow_profile'] = max_q < 0.05
    return {'checks':checks,'pressure_max_fixed_scale':max_p,'flow_max_fixed_scale':max_q,
            'fixed_scales':{'pressure_pa':10.,'flow_m3_s':5e-7},'native_inlet_error_peak_scale':inlet_error,
            'native_wall_max_residual_pa':wall_residual,'heart_sum_absolute_volume_balance_m3':h['sum_absolute_volume_balance_m3'],
            'heart_accepted_steps':h['accepted_steps'],'per_time':per_time}

if __name__ == '__main__':
    if len(sys.argv) not in (4, 5, 6):
        raise SystemExit('usage: audit_svoned_pulse.py UPSTREAM_DIR HEART_JSON NEW_REPORT [CELLS [STEPS]]')
    result=audit(Path(sys.argv[1]),Path(sys.argv[2]),int(sys.argv[4]) if len(sys.argv) >= 5 else 50,int(sys.argv[5]) if len(sys.argv) == 6 else 200)
    with Path(sys.argv[3]).open('x') as f:
        json.dump(result,f,indent=2,sort_keys=True,allow_nan=False); f.write('\n')
    print(json.dumps(result,sort_keys=True))
    if not all(result['checks'].values()):
        raise SystemExit('comparison failed; report retained')
