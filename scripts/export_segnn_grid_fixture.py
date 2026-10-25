#!/usr/bin/env python3
"""Reproduce the committed procedural preprocessing fixture with the pinned reference operators."""
import argparse,subprocess
from pathlib import Path
import hashlib,itertools,json,sys
import numpy as np,torch
from torch_cluster import fps,knn
from torch_geometric.data import Data
from torch_geometric.utils import to_undirected
parser=argparse.ArgumentParser(description=__doc__)
parser.add_argument('--upstream',type=Path,required=True)
parser.add_argument('--output',type=Path,required=True)
args=parser.parse_args()
assert subprocess.check_output(['git','-C',str(args.upstream),'rev-parse','HEAD'],text=True).strip()=='9fe4e852fb1ae174b4a9861a42a6291ec569710f'
assert not subprocess.check_output(['git','-C',str(args.upstream),'status','--porcelain'],text=True)
sys.path.insert(0,str(args.upstream.resolve()))
import transforms.pooling_cluster_sampling as pooling
pooling.fps=lambda points,ratio:fps(points,ratio=ratio,random_start=False)
n=7
id_for=lambda p:p[0]*n*n+p[1]*n+p[2]
positions=np.array([[i,j,k] for i in range(n) for j in range(n) for k in range(n)],dtype='f4')*np.float32(.01)
tets=[]
for base in itertools.product(range(n-1),repeat=3):
 for order in itertools.permutations(range(3)):
  p=list(base);tet=[id_for(p)]
  for axis in order:p[axis]+=1;tet.append(id_for(p))
  tets.append(tet)
boundaries={k:[] for k in ['inlet','wall','outlets']}
for i,p in enumerate(itertools.product(range(n),repeat=3)):
 if p[0]==0:boundaries['inlet'].append(i)
 elif p[0]==n-1:boundaries['outlets'].append(i)
 elif 0 in p or n-1 in p:boundaries['wall'].append(i)
volume={'schema':'segnn-tetrahedral-source-volume-v1','units':'unspecified_source_units','positions':positions.tolist(),'tetrahedra':tets,'boundaries':boundaries}
pos=torch.from_numpy(positions);t=torch.tensor(tets).T
edges=to_undirected(torch.cat((t[0:2],t[1:3],t[2:4],t[0:4:3]),1))
data=pooling.PoolingClusterSampling((1.,.04,.1),(None,.0568,.1372))(Data(pos=pos,edge_index=edges))
features=[]
for key in ['inlet','wall','outlets']:
 ids=torch.tensor(boundaries[key]);near=ids[knn(pos[ids],pos,k=1)[1]];features.append(pos[near]-pos)
scales=[];points=pos
for i in range(3):
 if i:points=points[data[f'scale{i}_sample_index'].long()]
 scales.append({'positions':points.tolist(),'edges':data[f'scale{i}_edge_index'].T.tolist(),'cluster':data[f'scale{i}_cluster_map'].tolist() if i else None})
fixture={'provenance':{'kind':'procedural unit cube grid in unspecified source units','generator':'data/surrogate-preprocess-validation/export_grid_fixture.py','torch':torch.__version__,'torch_cluster':'1.6.3+pt26cpu','upstream_commit':'9fe4e852fb1ae174b4a9861a42a6291ec569710f','fps':'random_start=False'},'volume':volume,
 'graph':{'schema':'segnn-hemodynamics-fimh2023-per-case-v1','units':'unspecified_source_units','features':torch.cat(features,1).tolist(),'scales':scales},
 'sample_indices':[data[f'scale{i}_sample_index'].tolist() for i in [1,2]]}
# Preserve the original provenance field so an independent regeneration is byte-identical.
p=args.output
with p.open('x') as f:json.dump(fixture,f,separators=(',',':'));f.write('\n')
print('Fixture',p.stat().st_size,'bytes',[(len(s['positions']),len(s['edges'])) for s in scales],hashlib.sha256(p.read_bytes()).hexdigest())
