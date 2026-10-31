#!/usr/bin/env python3
"""Independent coordinate-clustered contour audit on fixed public VMR planes."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import numpy as np
from validate_centerline_reference import FILES,reader

JOIN=1e-11

def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def contains_origin(poly):
    inside=False
    for a,b in zip(poly,poly[1:]+poly[:1]):
        d=b-a;t=np.clip(-np.dot(a,d)/np.dot(d,d),0.,1.)
        if np.linalg.norm(a+t*d)<=1e-10:raise ValueError('seed near boundary')
        if (a[1]>0)!=(b[1]>0) and 0<a[0]-a[1]*(b[0]-a[0])/(b[1]-a[1]):inside=not inside
    return inside


def selected_area(points,triangles,origin,normal):
    n=normal/np.linalg.norm(normal);axis=np.zeros(3);axis[np.argmin(np.abs(n))]=1.
    u=np.cross(n,axis);u/=np.linalg.norm(u);v=np.cross(n,u);d=(points-origin)@n
    if np.any(np.abs(d)<=1e-10):raise ValueError('plane near vertex')
    coords=[];buckets={};edges=[];adj={}
    def node(p):
        xy=np.array([np.dot(p-origin,u),np.dot(p-origin,v)])
        key=tuple(np.floor(xy/JOIN).astype(np.int64));matches=[]
        for i in (-1,0,1):
            for j in (-1,0,1):
                for index in buckets.get((key[0]+i,key[1]+j),()):
                    if np.linalg.norm(coords[index]-xy)<=JOIN:matches.append(index)
        if len(matches)>1:raise ValueError('ambiguous endpoint clustering')
        if matches:return matches[0]
        index=len(coords);coords.append(xy);buckets.setdefault(key,[]).append(index);return index
    cut_triangles=triangles[(d[triangles].min(axis=1)<0)&(d[triangles].max(axis=1)>0)]
    if len(cut_triangles)>2048:raise ValueError('segment bound')
    for tri in cut_triangles:
        xyz=points[tri];dist=d[tri];cut=[]
        for j in range(3):
            k=(j+1)%3
            if (dist[j]>0)==(dist[k]>0):continue
            cut.append(xyz[j]+dist[j]/(dist[j]-dist[k])*(xyz[k]-xyz[j]))
        if len(cut)!=2:raise ValueError('ambiguous triangle')
        a,b=cut;direction=np.cross(n,np.cross(xyz[1]-xyz[0],xyz[2]-xyz[0]))
        if np.dot(b-a,direction)<0:a,b=b,a
        ia,ib=node(a),node(b)
        if ia==ib:raise ValueError('collapsed segment')
        index=len(edges);edges.append((ia,ib,a,b));adj.setdefault(ia,[]).append(index);adj.setdefault(ib,[]).append(index)
    if not edges or any(len(e)!=2 for e in adj.values()):raise ValueError('open or branching contours')
    remaining=set(range(len(edges)));loops=[]
    while remaining:
        first=min(remaining);start=edges[first][0];current=start;previous=None;ids=[];poly=[]
        while True:
            poly.append(coords[current]);choices=[e for e in adj[current] if e!=previous]
            if len(choices)!=1 and previous is not None:raise ValueError('ambiguous traversal')
            edge=min(choices) if previous is None else choices[0]
            if edge not in remaining:raise ValueError('repeated contour edge')
            remaining.remove(edge);ids.append(edge);a,b,_,_=edges[edge];current=b if a==current else a;previous=edge
            if current==start:break
            if len(ids)>len(edges):raise ValueError('unbounded traversal')
        if len(ids)<3:raise ValueError('small contour')
        loops.append((poly,ids))
    selected=[x for x in loops if contains_origin(x[0])]
    if len(selected)!=1:raise ValueError('seed selection ambiguous')
    ids=selected[0][1];closure=np.zeros(3);area=0.
    for index in ids:
        _,_,a,b=edges[index];closure+=b-a;area+=np.dot(n,np.cross(a-origin,b-origin))/2
    return {'area_m2':abs(float(area)),'closure_m':float(np.linalg.norm(closure)),'segments':len(ids),'contours':len(loops)}


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('input_directory',type=Path);p.add_argument('first_result_directory',type=Path);p.add_argument('new_report',type=Path)
    a=p.parse_args();root=a.input_directory;first=a.first_result_directory
    for name,want in FILES.items():
        if sha(root/name)!=want:raise ValueError('input hash mismatch')
    data=reader(root/'vmr-0159-aorta-surface.vtp');points=data('.//Points/DataArray').reshape(-1,3).astype(float)*0.01
    triangles=data('.//Polys/DataArray[@Name="connectivity"]').reshape(-1,3)
    planes=np.loadtxt(first/'planes.txt');rows=json.loads((first/'sections.json').read_text())['results']
    if planes.shape!=(5,6) or len(rows)!=5:raise ValueError('unexpected plane set')
    outcomes=[]
    for i,(plane,row) in enumerate(zip(planes,rows)):
        if row.get('status')!='ok':
            outcomes.append({'index':i,'passes':False,'reason':row.get('error','native section rejected')})
            continue
        ref=selected_area(points,triangles,plane[:3],plane[3:]);delta=abs(row['area_m2']-ref['area_m2']);bound=1e-14+1e-8*ref['area_m2']
        outcomes.append({'index':i,'contours':ref['contours'],'segments':ref['segments'],'closure_m':ref['closure_m'],
                         'absolute_difference_m2':delta,'allowed_difference_m2':bound,
                         'passes':row['status']=='ok' and row['contours']==ref['contours'] and row['segments']==ref['segments'] and ref['closure_m']<=1e-8 and delta<=bound})
    result={'scope':'same public research geometry; arithmetic comparison, not medical validation','sections':outcomes}
    with a.new_report.open('x') as f:json.dump(result,f,indent=2,sort_keys=True,allow_nan=False);f.write('\n')
    print(json.dumps(result,sort_keys=True))
    if not all(x['passes'] for x in outcomes):raise SystemExit('contour audit failed')

if __name__=='__main__':main()
