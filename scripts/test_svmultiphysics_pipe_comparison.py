#!/usr/bin/env python3
"""Exercise comparison guards with fabricated, scaled reference fields."""
import argparse
import copy
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from audit_svmultiphysics_pipe_tetra import read_output


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument('mapping', type=Path)
    parser.add_argument('fluid_tetra', type=Path)
    parser.add_argument('solid_tetra', type=Path)
    args = parser.parse_args()
    ref = json.loads(args.mapping.read_text())
    fluid, _ = read_output(args.fluid_tetra)
    solid, _ = read_output(args.solid_tetra)
    length, mass, time = .01, .001, 1.
    fref, sref = ref['domains']['fluid'], ref['domains']['solid']
    fv, sp = len(fref['points']), len(sref['points'])
    velocity = np.zeros((len(fluid),3))
    pressure = np.zeros(len(fluid))
    displacement = np.zeros((len(solid),3))
    velocity[:fv] = np.asarray(fref['fields']['Velocity'])*length/time
    pressure[:fv] = np.asarray(fref['fields']['Pressure'])*mass/(length*time*time)
    displacement[:sp] = np.asarray(sref['fields']['FS_Displacement'])*length
    trace = {'schema':'heart-svmultiphysics-pipe-fsi-probe-v1','completed':True,
        'solid_vertices':len(solid),'fluid_vertices':len(fluid),'fluid_nodes':len(fluid),
        'solid_time':5e-4*time,'dt':1e-4*time,'density':mass/length**3,
        'young_modulus':1e7*mass/(length*time*time),'poisson_ratio':.3,
        'solid_points':(solid*length).tolist(),'fluid_velocity':velocity.tolist(),
        'fluid_pressure':pressure.tolist(),'solid_displacement':displacement.tolist()}
    comparison = Path(__file__).with_name('compare_svmultiphysics_pipe_reference.py')
    with tempfile.TemporaryDirectory(prefix='heart-pipe-comparison-') as temporary:
        root = Path(temporary)
        for name in ('exact', 'pressure_offset', 'wrong_time', 'wrong_material', 'wrong_geometry', 'nonfinite', 'bad_scale'):
            data = copy.deepcopy(trace)
            if name == 'pressure_offset':
                for i in range(fv): data['fluid_pressure'][i] += 25.
            if name == 'wrong_time': data['solid_time'] = 1e-4
            if name == 'wrong_material': data['young_modulus'] *= 2
            if name == 'wrong_geometry': data['solid_points'][0][0] += .01
            if name == 'nonfinite': data['fluid_velocity'][0][0] = float('nan')
            path = root/(name+'.json')
            path.write_text(json.dumps(data))
            out = root/(name+'-comparison.json')
            value = '-1' if name == 'bad_scale' else str(length)
            result = subprocess.run([sys.executable,str(comparison),str(args.mapping),str(args.fluid_tetra),
                str(args.solid_tetra),str(path),str(out),'--length-m',value,'--mass-kg',str(mass),'--time-s',str(time)],
                capture_output=True,text=True,check=False)
            success = name in ('exact','pressure_offset')
            if (result.returncode == 0) != success:
                raise RuntimeError(name + ': unexpected result: ' + result.stderr)
            if success:
                report = json.loads(out.read_text())
                if (report['fluid_velocity']['rms'] > 1e-14 or report['solid_displacement']['rms'] > 1e-14
                        or report['fluid_pressure_offset_adjusted']['rms'] > 1e-11
                        or abs(report['pressure_mean_offset']-(25. if name == 'pressure_offset' else 0.)) > 1e-11
                        or report['scientific_acceptance'] is not False):
                    raise RuntimeError(name + ': incorrect metrics')
            print(name + (' passed' if success else ' rejected'))


if __name__ == '__main__':
    main()
