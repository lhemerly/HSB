#!/usr/bin/env python3
"""Independent oriented-segment audit of fixed public VMR surface sections.

Data and plane coordinates remain in a caller-selected local directory. This
is a geometric arithmetic check, not patient validation or dataset publication.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess
import numpy as np
from validate_centerline_reference import FILES,reader

SCALE=0.01
FRACTIONS=(0.15,0.30,0.50,0.70,0.85)


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def reference(points,triangles,origin,normal):
    """Sum oriented cut segments directly, without assembling polygon loops."""
    n=normal/np.linalg.norm(normal);d=(points-origin)@n
    if np.any(np.abs(d)<=1e-10):raise ValueError('plane near vertex')
    total=np.zeros(3);integral=0.;count=0
    for tri in triangles:
        xyz=points[tri];dist=d[tri];cut=[]
        for j in range(3):
            k=(j+1)%3
            if (dist[j]>0)==(dist[k]>0):continue
            f=dist[j]/(dist[j]-dist[k]);cut.append(xyz[j]+f*(xyz[k]-xyz[j]))
        if not cut:continue
        if len(cut)!=2:raise ValueError('ambiguous triangle')
        a,b=cut;direction=np.cross(n,np.cross(xyz[1]-xyz[0],xyz[2]-xyz[0]))
        if np.dot(b-a,direction)<0:a,b=b,a
        total+=b-a;integral+=np.dot(n,np.cross(a-origin,b-origin))/2;count+=1
    if not count:raise ValueError('no intersections')
    return {'area_m2':abs(float(integral)),'closure_m':float(np.linalg.norm(total)),'segments':count}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input_directory',type=Path);p.add_argument('binary',type=Path);p.add_argument('new_output_directory',type=Path)
    a=p.parse_args();root=a.input_directory.resolve();binary=a.binary.resolve();output=a.new_output_directory.resolve()
    for name,want in FILES.items():
        if sha(root/name)!=want:raise ValueError('input hash mismatch')
    output.mkdir()
    surface=reader(root/'vmr-0159-aorta-surface.vtp');points=surface('.//Points/DataArray').reshape(-1,3).astype(float)*SCALE
    triangles=surface('.//Polys/DataArray[@Name="connectivity"]').reshape(-1,3)
    cl=reader(root/'vmr-0159-aorta-centerline.vtp');coords=cl('.//Points/DataArray').reshape(-1,3).astype(float)*SCALE
    connectivity=cl('.//Lines/DataArray[@Name="connectivity"]');offsets=cl('.//Lines/DataArray[@Name="offsets"]');path=connectivity[:offsets[0]]
    planes=[]
    for fraction in FRACTIONS:
        i=int((len(path)-1)*fraction);point=coords[path[i]];normal=coords[path[i+3]]-coords[path[i-3]]
        if not np.isfinite(normal).all() or np.linalg.norm(normal)==0:raise ValueError('invalid reference tangent')
        planes.append((point,normal))
    plane_file=output/'planes.txt'
    with plane_file.open('x') as f:
        for point,normal in planes:f.write(' '.join(format(float(x),'.17g') for x in (*point,*normal))+'\n')
    native=output/'sections.json'
    proc=subprocess.run([str(binary),str(root/'vmr-0159-aorta-surface.vtp'),str(SCALE),str(plane_file),str(native)],capture_output=True,text=True,timeout=120,check=False)
    (output/'native.stdout').write_text(proc.stdout);(output/'native.stderr').write_text(proc.stderr)
    if proc.returncode:raise RuntimeError('native section harness failed')
    rows=json.loads(native.read_text())['results']
    if len(rows)!=len(FRACTIONS):raise ValueError('section count')
    result=[]
    for fraction,(point,normal),row in zip(FRACTIONS,planes,rows):
        item={'fraction':fraction,'native_status':row['status']}
        if row['status']=='ok' and row['contours']==1:
            ref=reference(points,triangles,point,normal)
            delta=abs(row['area_m2']-ref['area_m2']);bound=1e-14+1e-8*ref['area_m2']
            item.update({'reference_area_m2':ref['area_m2'],'absolute_difference_m2':delta,'allowed_difference_m2':bound,
                         'closure_m':ref['closure_m'],'native_segments':row['segments'],'reference_segments':ref['segments'],
                         'passes':delta<=bound and ref['closure_m']<=1e-8})
        else:item.update({'passes':False,'reason':row.get('error','multiple contours')})
        result.append(item)
    receipt={'scope':'public research surface; geometric arithmetic only; not clinical validation',
             'input_sha256':FILES,'binary_sha256':sha(binary),'coordinate_scale_to_m':SCALE,'sections':result}
    (output/'summary.json').write_text(json.dumps(receipt,indent=2,sort_keys=True,allow_nan=False)+'\n')
    print(json.dumps(receipt,sort_keys=True))
    if not all(x['passes'] for x in result):raise SystemExit('one or more predefined sections failed or were not comparable')

if __name__=='__main__':main()
