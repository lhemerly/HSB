#!/usr/bin/env python3
"""Geometry-only mesh-distance gradient and nearest-wall direction features.

These are geometric model features, not independently validated flow directions,
wall normals, centerlines, or a velocity/pressure solution. No field file is read.
"""
import json
import argparse
from pathlib import Path
import time
import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import dijkstra
from scipy.spatial import cKDTree
from prepare_coronary_reference import sha

def main():
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--manifest',type=Path,default=Path('scripts/coronary-boundary-assets.json'))
    args=parser.parse_args();manifest=json.loads(args.manifest.read_text());root=Path(manifest['output_root'])
    output=root/'directions';output.mkdir()
    for item in manifest['cases']:
        if item['split']=='evaluation_reserved':continue
        start=time.monotonic();directory=root/'prepared'/item['case'];report=json.loads((directory/'preparation.json').read_text())
        mesh=np.load(directory/'mesh.npz',allow_pickle=False);g=np.load(directory/'geometry.npz',allow_pickle=False)
        p=mesh['positions'];t=mesh['cells'];selected=g['volume_node_ids'];boundary=mesh['boundary_faces'];labels=mesh['boundary_labels']
        wall=np.unique(boundary[labels==report['wall_label']]);inlet_label=next(x['label'] for x in report['ports'] if x['is_inlet'])
        inlet=np.unique(boundary[labels==inlet_label])
        pairs=np.concatenate([t[:,[i,j]] for i in range(4) for j in range(i+1,4)]);pairs.sort(axis=1);pairs=np.unique(pairs,axis=0)
        delta=p[pairs[:,1]]-p[pairs[:,0]];length=np.linalg.norm(delta,axis=1);unit=delta/length[:,None]
        graph=sparse.csr_matrix((np.tile(length,2),(np.concatenate([pairs[:,0],pairs[:,1]]),np.concatenate([pairs[:,1],pairs[:,0]]))),shape=(len(p),len(p)))
        distance=dijkstra(graph,directed=True,indices=inlet,min_only=True)
        np.testing.assert_array_equal(distance[selected],g['port_distance_source'][:,int(np.flatnonzero(g['port_is_inlet'])[0])])
        matrix=np.zeros((len(p),3,3));rhs=np.zeros((len(p),3))
        slope=(distance[pairs[:,1]]-distance[pairs[:,0]])/length
        for axis in range(3):
            value=unit[:,axis]*slope
            np.add.at(rhs[:,axis],pairs[:,0],value);np.add.at(rhs[:,axis],pairs[:,1],value)
            for other in range(3):
                value=unit[:,axis]*unit[:,other]
                np.add.at(matrix[:,axis,other],pairs[:,0],value);np.add.at(matrix[:,axis,other],pairs[:,1],value)
        gradient=np.linalg.solve(matrix[selected],rhs[selected,:,None])[:,:,0]
        magnitude=np.linalg.norm(gradient,axis=1);assert np.isfinite(gradient).all() and np.all(magnitude>1e-12)
        direction=gradient/magnitude[:,None]
        distance_to_wall,nearest=cKDTree(p[wall]).query(p[selected],k=1,workers=1)
        np.testing.assert_array_equal(distance_to_wall,g['wall_distance_source'])
        radial=(p[selected]-p[wall[nearest]])/distance_to_wall[:,None]
        path=output/(item['case']+'.npz');np.savez_compressed(path,inlet_distance_gradient_direction=direction,nearest_wall_direction=radial)
        record={'case':item['case'],'geometry_only':True,'input_sha256':{str(directory/f):sha(directory/f) for f in ['mesh.npz','geometry.npz','preparation.json']},
                'script_sha256':sha(__file__),'output_sha256':sha(path),'wall_seconds':time.monotonic()-start,'minimum_gradient_norm':float(magnitude.min()),'maximum_gradient_norm':float(magnitude.max())}
        (output/(item['case']+'.json')).write_text(json.dumps(record,indent=2)+'\n');print(json.dumps(record),flush=True)

if __name__=='__main__':main()
