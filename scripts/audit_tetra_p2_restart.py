#!/usr/bin/env python3
"""Independently parse and check one synthetic P2 checkpoint fixture."""
import hashlib
import itertools
import json
import math
import struct
import sys
from collections import Counter
from pathlib import Path


def sha(data): return hashlib.sha256(data).hexdigest()
def main():
    if len(sys.argv) != 3: raise SystemExit('usage: audit_tetra_p2_restart.py FIXTURE_DIR OUTPUT_JSON')
    root = Path(sys.argv[1]); layout = (root/'layout.bin').read_bytes(); split = (root/'split.bin').read_bytes()
    final = (root/'resumed.bin').read_bytes(); assert final == (root/'uninterrupted.bin').read_bytes()
    assert layout[:8] == b'HEMOP2L1'
    nv,nc,nn,nb,nt,nk,gauge = struct.unpack_from('<7Q',layout,8)
    assert (nv,nc,nn)==(8,6,27) and gauge<nv and nb<=nn and nk<=nt
    density, viscosity = struct.unpack_from('<2d',layout,64)
    form=layout[80]; tolerances=struct.unpack_from('<3d',layout,81)
    maxnodes,maxcells,maxnonzeros,maxiterations,maxwork,restart,maxdense=struct.unpack_from('<7Q',layout,105)
    residual_tol,pivot=struct.unpack_from('<2d',layout,161)
    assert density>0 and viscosity>0 and form in (0,1) and all(math.isfinite(x) and x>=0 for x in tolerances)
    assert nn<=maxnodes and nc<=maxcells and min(maxnonzeros,maxiterations,maxwork,restart)>0
    assert residual_tol>0 and pivot>0 and maxdense<=512
    position=177
    def triples(count):
        nonlocal position
        values=[struct.unpack_from('<3d',layout,position+24*i) for i in range(count)];position+=24*count
        assert all(math.isfinite(x) for a in values for x in a)
        return values
    vertices=triples(nv)
    cells=[struct.unpack_from('<4I',layout,position+16*i) for i in range(nc)];position+=16*nc
    nodes=triples(nn)
    elements=[struct.unpack_from('<10Q',layout,position+80*i) for i in range(nc)];position+=80*nc
    def indices(count):
        nonlocal position
        values=list(struct.unpack_from(f'<{count}Q',layout,position)) if count else [];position+=8*count;return values
    boundary=indices(nb); traction=indices(nt); kinetic=indices(nk)
    assert position==len(layout) and nodes[:nv]==vertices
    assert min(p[2] for p in vertices)==0. and max(p[2] for p in vertices)==1.01
    edge_local=[(0,1),(0,2),(0,3),(1,2),(1,3),(2,3)]; global_edges={}; face_counts=Counter()
    for cell,elem in zip(cells,elements):
        assert len(set(cell))==4 and all(v<nv for v in cell) and tuple(elem[:4])==cell
        for slot,(a,b) in enumerate(edge_local):
            edge=tuple(sorted((cell[a],cell[b]))); node=elem[4+slot]
            assert nv<=node<nn and (edge not in global_edges or global_edges[edge]==node)
            global_edges[edge]=node
            midpoint=tuple(vertices[edge[0]][axis]/2+vertices[edge[1]][axis]/2 for axis in range(3))
            assert nodes[node]==midpoint
        for face in itertools.combinations(cell,3): face_counts[tuple(sorted(face))]+=1
    exterior=sorted(face for face,count in face_counts.items() if count==1)
    assert all(count in (1,2) for count in face_counts.values())
    assert len(set(traction))==nt and all(f<len(exterior) for f in traction)
    assert len(set(kinetic))==nk and set(kinetic).issubset(traction)
    constrained=set()
    for idx,face in enumerate(exterior):
        if idx not in traction:
            constrained.update(face)
            constrained.update(global_edges[tuple(sorted(pair))] for pair in itertools.combinations(face,2))
    assert boundary==sorted(constrained)
    def state(data):
        assert data[:8]==b'HEMOP2S1'
        vn,pn,has,time=struct.unpack_from('<3Qd',data,8)
        assert (vn,pn,has)==(nn,nv,1) and len(data)==40+24*nn+8*nv+24*nn
        floats=struct.unpack_from(f'<{6*nn+nv}d',data,40);assert all(math.isfinite(x) for x in floats)
        velocity=[floats[3*i:3*i+3] for i in range(nn)]
        pressure=floats[3*nn:3*nn+nv]; residual=floats[3*nn+nv:]
        assert all(velocity[i]==(0.,0.,0.) for i in boundary)
        return {'time_s':time,'maximum_velocity_m_s':max(abs(x) for v in velocity for x in v),
                'maximum_pressure_pa':max(abs(x) for x in pressure),
                'maximum_momentum_residual_n':max(abs(x) for x in residual),'sha256':sha(data)}
    first,last=state(split),state(final)
    assert math.isclose(first['time_s'],0.01,rel_tol=0.,abs_tol=1e-15)
    assert math.isclose(last['time_s'],0.02,rel_tol=0.,abs_tol=1e-15)
    assert first['maximum_velocity_m_s']>1e-6 and last['maximum_momentum_residual_n']>0.
    result={'layout_bytes':len(layout),'state_bytes':len(final),'layout_sha256':sha(layout),
            'vertices':nv,'cells':nc,'velocity_nodes':nn,'boundary_nodes':nb,'traction_faces':nt,
            'split':first,'final':last,'restart_exact':True,
            'scope':'One synthetic deformed-mesh P2 fixture. Independent layout and field checks; momentum-residual provenance and full coupled FSI checkpoint are not established.'}
    Path(sys.argv[2]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print('independent P2 restart audit passed')
if __name__=='__main__':main()
