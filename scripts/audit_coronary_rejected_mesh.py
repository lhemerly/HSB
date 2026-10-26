#!/usr/bin/env python3
"""Confirm the rejected source mesh's orientation predicates in exact arithmetic.

Fractions represent the stored IEEE-754 coordinates exactly. This checks the
reported adjacent-face defect, not all possible nonadjacent intersections.
"""
import json
import argparse
from fractions import Fraction
from pathlib import Path
import numpy as np
from prepare_coronary_reference import sha

def determinant(a,b,c):
    return (a[0]*(b[1]*c[2]-b[2]*c[1])
            -a[1]*(b[0]*c[2]-b[2]*c[0])
            +a[2]*(b[0]*c[1]-b[1]*c[0]))

def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--root',type=Path,default=Path('data/coronary-boundary-validation'))
    parser.add_argument('--case',default='0145_H_CORO_KD');args=parser.parse_args()
    root=args.root;input_path=root/'prepared'/args.case/'mesh.npz'
    mesh=np.load(input_path,allow_pickle=False);p=mesh['positions'];t=mesh['cells']
    faces=np.concatenate([t[:,[j for j in range(4) if j!=i]] for i in range(4)]);faces.sort(axis=1)
    owners=np.tile(np.arange(len(t)),4);opposite=np.concatenate([t[:,i] for i in range(4)])
    order=np.lexsort((faces[:,2],faces[:,1],faces[:,0]));faces=faces[order];owners=owners[order];opposite=opposite[order]
    paired=np.flatnonzero(np.all(faces[1:]==faces[:-1],axis=1))
    av=np.cross(p[faces[paired,1]]-p[faces[paired,0]],p[faces[paired,2]]-p[faces[paired,0]])
    first=np.einsum('ij,ij->i',av,p[opposite[paired]]-p[faces[paired,0]])
    second=np.einsum('ij,ij->i',av,p[opposite[paired+1]]-p[faces[paired,0]])
    bad=paired[(np.sign(first)==np.sign(second))|(first==0)|(second==0)]
    assert 0<len(bad)<=5000
    row={'case':args.case,'same_side_faces':len(bad),'examples':[{'face':faces[k].tolist(),
         'cells':[int(owners[k]),int(owners[k+1])],
         'global_elements':[int(mesh['global_element_ids'][owners[k]]),int(mesh['global_element_ids'][owners[k+1]])],
         'opposite_vertices':[int(opposite[k]),int(opposite[k+1])]} for k in bad]}
    results=[]
    for example in row['examples']:
        a,b,c=[list(map(Fraction,p[i])) for i in example['face']]
        edge1=[y-x for x,y in zip(a,b)];edge2=[y-x for x,y in zip(a,c)];values=[]
        for cell,opposite in zip(example['cells'],example['opposite_vertices']):
            assert set(t[cell])==set(example['face']+[opposite])
            v=list(map(Fraction,p[opposite]));value=determinant(edge1,edge2,[y-x for x,y in zip(a,v)])
            values.append(value)
        assert 0 in values or (values[0]>0)==(values[1]>0)
        results.append({**example,'exact_signs':[0 if x==0 else 1 if x>0 else -1 for x in values],
                        'signed_six_volumes_source_cubed':[float(x) for x in values]})
    report={'case':row['case'],'same_side_faces_exactly_confirmed':len(results),'faces':results,
            'input_sha256':sha(input_path),'script_sha256':sha(__file__),
            'disposition':'excluded from revised training cohort; no repair or relaxed admission',
            'source_coordinates_modified':False,'all_nonadjacent_intersections_checked':False}
    path=root/'rejected-mesh-exact.json';assert not path.exists();path.write_text(json.dumps(report,indent=2)+'\n')
    print(json.dumps(report),flush=True)

if __name__=='__main__':main()
