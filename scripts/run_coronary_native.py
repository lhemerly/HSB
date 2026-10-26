#!/usr/bin/env python3
"""Admit all four full source volumes natively and audit sampled fields/ports."""
import json
import argparse
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
import zipfile
import numpy as np
from prepare_coronary_reference import sha

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--manifest',type=Path,default=Path('scripts/coronary-boundary-assets.json'))
    args=parser.parse_args();manifest=json.loads(args.manifest.read_text());root=Path(manifest['output_root']);out=root/'native';out.mkdir();rows=[]
    binary=Path('target/release/examples/coronary_boundary_reference')
    for item in manifest['cases']:
        if item['split']=='evaluation_reserved':continue
        prepared=root/'prepared'/item['case'];report=json.loads((prepared/'preparation.json').read_text())
        mesh=np.load(prepared/'mesh.npz',allow_pickle=False);g=np.load(prepared/'geometry.npz',allow_pickle=False)
        boundaries=np.column_stack([mesh['boundary_faces'],mesh['boundary_labels']]).tolist()
        request={'schema':'hemo-coronary-boundary-reference-v1','source_units_status':'declared_unverified',
                 'metres_per_source_unit':.01,'velocity_to_m_s':.01,'pressure_to_pa':.1,'wall_label':report['wall_label'],
                 'boundary_faces':boundaries,'interior_nodes':g['volume_node_ids'].tolist(),
                 'snapshots':[{'id':str(s),'velocity_array':f'velocity_{s:05}','pressure_array':f'pressure_{s:05}'} for s in g['source_steps'].tolist()]}
        request_path=out/(item['case']+'-request.json');request_path.write_text(json.dumps(request,separators=(',',':'))+'\n')
        destination=out/item['case'];log=out/(item['case']+'.log');start=time.monotonic()
        with tempfile.TemporaryDirectory(prefix='coronary-native-',dir=root) as temp:
            input_path=Path(temp)/'reference.vtu'
            with zipfile.ZipFile(report['source_archives']['result']['path']) as archive, archive.open(report['result_member']) as source, input_path.open('xb') as target:
                shutil.copyfileobj(source,target,4*1024*1024)
            assert sha(input_path)==report['result_member_sha256']
            command=[str(binary),str(input_path),str(request_path),str(destination)]
            with log.open('x') as stream:result=subprocess.run(command,stdout=stream,stderr=subprocess.STDOUT)
            assert result.returncode==0,(item['case'],result.returncode)
        elapsed=time.monotonic()-start
        native=json.loads((destination/'reference.json').read_text());checks=0
        np.testing.assert_array_equal(np.fromfile(destination/'positions.f64',dtype='<f8').reshape(-1,3),mesh['positions']*.01);checks+=1
        np.testing.assert_array_equal(np.fromfile(destination/'cells.u32',dtype='<u4').reshape(-1,4),mesh['cells']);checks+=1
        np.testing.assert_array_equal(native['interior_nodes'],g['volume_node_ids']);checks+=1
        truth=np.load(prepared/'targets.npz',allow_pickle=False)['fields_source']*[.01,.01,.01,.1]
        actual=np.fromfile(destination/'interior-fields.f64',dtype='<f8').reshape(truth.shape)
        np.testing.assert_array_equal(actual,truth);checks+=1
        traces=np.load(prepared/'boundary_diagnostics.npz',allow_pickle=False)
        for i,frame in enumerate(native['snapshots']):
            by_id={p['id']:p for p in frame['ports']}
            assert set(by_id)=={p['label'] for p in report['ports']}
            for j,p in enumerate(report['ports']):
                observation=by_id[p['label']]
                np.testing.assert_allclose(observation['area_m2'],p['area_source_squared']*.01**2,rtol=3e-12,atol=1e-18)
                np.testing.assert_allclose(observation['outward_flow_m3_s'],traces['outward_flow_source'][i,j]*.01**3,rtol=3e-12,atol=1e-18)
                np.testing.assert_allclose(observation['area_mean_pressure_pa'],traces['mean_pressure_source'][i,j]*.1,rtol=3e-12,atol=1e-8);checks+=3
        row={'case':item['case'],'checks':checks,'points':native['points'],'tetrahedra':native['tetrahedra'],'snapshots':len(native['snapshots']),
             'command':command,'exit_code':result.returncode,'wall_seconds_including_temporary_extraction':elapsed,'log_sha256':sha(log),
             'request_sha256':sha(request_path),'native_sha256':{p.name:sha(p) for p in destination.iterdir() if p.is_file()},
             'source_preparation_sha256':sha(prepared/'preparation.json')};rows.append(row);print(json.dumps({k:v for k,v in row.items() if k in ['case','checks','points','tetrahedra','snapshots','wall_seconds_including_temporary_extraction']}),flush=True)
    result={'schema':'hemo-coronary-boundary-native-validation-v1','passed':True,'cases':rows,'checks':sum(x['checks'] for x in rows),
            'binary_sha256':sha(binary),'script_sha256':sha(__file__),'physical_units_verified':False,'timestamps_verified':False,'scientific_acceptance':False}
    (out/'validation.json').write_text(json.dumps(result,indent=2)+'\n')

if __name__=='__main__':main()
