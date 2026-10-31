#!/usr/bin/env python3
"""Independently inspect a synthetic joint FSI/circulation restart fixture."""
import hashlib
import json
import math
import struct
import sys
from pathlib import Path
import numpy as np


def sha(data):
    return hashlib.sha256(data).hexdigest()


def envelope(data):
    assert data[:8] == b'HEMOFC01' and struct.unpack_from('<II', data, 8) == (1, 0)
    lengths = struct.unpack_from('<7Q', data, 48)
    assert len(data) == 104 + sum(lengths) + 32 and hashlib.sha256(data[:-32]).digest() == data[-32:]
    chunks = []
    offset = 104
    for length in lengths:
        chunks.append(data[offset:offset + length]); offset += length
    return json.loads(chunks[0]), chunks[1:]


def fluid(layout, state):
    assert layout[:8] == b'HEMOP2L1' and state[:8] == b'HEMOP2S1'
    nv, nc, nn, nb, nt, nk, gauge = struct.unpack_from('<7Q', layout, 8)
    assert gauge < nv and nb <= nn and nk <= nt
    offset = 177
    points = np.asarray(struct.unpack_from(f'<{3*nv}d', layout, offset)).reshape(nv, 3); offset += 24*nv
    cells = np.asarray(struct.unpack_from(f'<{4*nc}I', layout, offset)).reshape(nc, 4); offset += 16*nc
    nodes = np.asarray(struct.unpack_from(f'<{3*nn}d', layout, offset)).reshape(nn, 3); offset += 24*nn
    elements = np.asarray(struct.unpack_from(f'<{10*nc}Q', layout, offset)).reshape(nc, 10); offset += 80*nc
    assert offset + 8*(nb+nt+nk) == len(layout)
    assert np.array_equal(points, nodes[:nv]) and np.array_equal(elements[:,:4], cells)
    edges = {}
    for cell, element in zip(cells, elements):
        assert len(set(cell)) == 4 and max(cell) < nv
        for i, (a, b) in enumerate(((0,1),(0,2),(0,3),(1,2),(1,3),(2,3))):
            edge = tuple(sorted((cell[a],cell[b]))); node = element[4+i]
            assert nv <= node < nn and (edge not in edges or edges[edge] == node)
            edges[edge] = node
            assert np.array_equal(nodes[node], points[edge[0]]/2 + points[edge[1]]/2)
    assert struct.unpack_from('<3Q', state, 8) == (nn, nv, 1)
    time = struct.unpack_from('<d', state, 32)[0]
    assert len(state) == 40 + 48*nn + 8*nv
    assert np.isfinite(np.frombuffer(state, '<f8', offset=40)).all()
    vertices = points[cells]
    volume = float(np.sum(np.abs(np.linalg.det(vertices[:,1:,:] - vertices[:,0:1,:])))/6)
    return time, volume, {'vertices':nv, 'cells':nc, 'velocity_nodes':nn, 'volume_m3':volume}


def solid(layout, state):
    assert layout[:8] == b'HEMODL01' and state[:8] == b'HEMODS01'
    n, nc = struct.unpack_from('<QQ', layout, 8)
    young, poisson, lame, mu = struct.unpack_from('<4d', layout, 24)
    assert math.isclose(mu, young/(2*(1+poisson)), rel_tol=1e-14)
    assert math.isclose(lame, young*poisson/((1+poisson)*(1-2*poisson)), rel_tol=1e-14)
    assert len(layout) == 112+59*n+16*nc and len(state) == 40+96*n
    points=[]; masses=[]; fixed=[]; off=112
    for _ in range(n):
        x,y,z,m,_,_,_ = struct.unpack_from('<7d',layout,off)
        flags=tuple(layout[off+56:off+59]); assert all(f in (0,1) for f in flags) and m>0
        points.append((x,y,z)); masses.append(m); fixed.append(flags); off+=59
    cells=np.asarray(struct.unpack_from(f'<{4*nc}I',layout,off)).reshape(nc,4)
    assert struct.unpack_from('<Q',state,8)[0] == n
    time, saved_kinetic, saved_strain = struct.unpack_from('<3d',state,16)
    fields=np.asarray(struct.unpack_from(f'<{12*n}d',state,40)).reshape(4,n,3)
    assert np.isfinite(fields).all()
    displacement, velocity, acceleration, force = fields
    points=np.asarray(points); masses=np.asarray(masses); fixed=np.asarray(fixed,dtype=bool)
    assert np.all(displacement[fixed]==0) and np.all(velocity[fixed]==0) and np.all(acceleration[fixed]==0)
    kinetic=float(np.sum(.5*masses[:,None]*velocity**2)); strain_energy=0.; internal=np.zeros((n,3))
    for cell in cells:
        assert len(set(cell)) == 4 and max(cell)<n
        vertices=points[cell]; gradients=np.linalg.inv(np.column_stack((np.ones(4),vertices)))[1:,:].T
        volume=abs(float(np.linalg.det((vertices[1:]-vertices[0]).T)))/6
        grad=displacement[cell].T @ gradients; strain=.5*(grad+grad.T)
        stress=2*mu*strain+lame*np.trace(strain)*np.eye(3)
        strain_energy+=.5*volume*float(np.sum(stress*strain))
        for local,vertex in enumerate(cell): internal[vertex]+=volume*(stress @ gradients[local])
    residual=float(np.linalg.norm((masses[:,None]*acceleration+internal-force)[~fixed]))
    assert abs(kinetic-saved_kinetic)<=max(1e-18,abs(saved_kinetic)*1e-12)
    assert abs(strain_energy-saved_strain)<=max(1e-18,abs(saved_strain)*1e-12) and residual<=1e-9
    return time, {'vertices':n, 'cells':nc, 'free_force_residual_n':residual,
                  'strain_energy_error_j':abs(strain_energy-saved_strain), 'kinetic_error_j':abs(kinetic-saved_kinetic)}


def circulation(layout, state):
    assert layout[:8] == b'HEMOCL01' and state[:8] == b'HEMOCS01'
    off=8
    def u64():
        nonlocal off
        x=struct.unpack_from('<Q',layout,off)[0]; off+=8; return x
    def f64():
        nonlocal off
        x=struct.unpack_from('<d',layout,off)[0]; off+=8; return x
    n=u64(); laws=[]
    for _ in range(n):
        unstressed=f64(); tag=layout[off]; off+=1
        assert tag==0
        laws.append((unstressed,f64(),f64()))
    count=u64(); off+=count*32
    count=u64(); off+=count*41
    off+=8*4+1
    count=u64(); off+=count*16
    netlen=u64(); net=layout[off:off+netlen]; assert off+netlen==len(layout)
    assert net[:8] in (b'HEMO1DL1',b'HEMO1DL2',b'HEMO1DL3')
    pos=65; nodes=struct.unpack_from('<Q',net,pos)[0]; pos+=8+nodes
    segments=struct.unpack_from('<Q',net,pos)[0]; pos+=8
    segment_data=[]
    for _ in range(segments):
        pos+=4+16; tag=net[pos]; pos+=1
        assert tag in (0,1)
        if tag==0: pos+=8
        length=struct.unpack_from('<d',net,pos)[0]; pos+=56+8
        cells=struct.unpack_from('<Q',net,pos)[0]; pos+=8
        assert length>0 and cells>0
        segment_data.append((length,cells))
    assert pos==len(net)
    sn, state_netlen=struct.unpack_from('<QQ',state,8)
    assert sn==n and len(state)==24+8*n+state_netlen
    vols=struct.unpack_from(f'<{n}d',state,24); assert all(math.isfinite(v) and v>0 for v in vols)
    time=struct.unpack_from('<d',state,24+8*n)[0]; off=32+8*n
    vessel_volume=0.
    for length,cells in segment_data:
        values=np.asarray(struct.unpack_from(f'<{2*cells}d',state,off)).reshape(cells,2); off+=16*cells
        assert np.isfinite(values).all() and np.all(values[:,0]>0)
        vessel_volume+=float(values[:,0].sum())*length/cells
    assert off==len(state)
    pressures=[ref+(v-u)/compliance for v,(u,compliance,ref) in zip(vols,laws)]
    return time, sum(vols)+vessel_volume, pressures, {'compartments':n,'segments':segments,'vessel_volume_m3':vessel_volume}


def main():
    if len(sys.argv)!=3: raise SystemExit('usage: audit_tetra_fsi_checkpoint.py FIXTURE_DIR OUTPUT_JSON')
    root=Path(sys.argv[1]); split=(root/'split.bin').read_bytes(); final=(root/'resumed.bin').read_bytes()
    assert final==(root/'uninterrupted.bin').read_bytes()
    report={}
    for name,data,expected_steps in [('split',split,1),('final',final,2)]:
        meta, parts=envelope(data); assert len(meta['steps'])==expected_steps
        ft,fv,fd=fluid(parts[0],parts[1]); st,sd=solid(parts[2],parts[3]); ct,cv,pressures,cd=circulation(parts[4],parts[5])
        last=meta['steps'][-1]; assert ft==st==ct==last['time_s']
        assert math.isclose(ft,expected_steps*.0001,rel_tol=0,abs_tol=1e-15)
        assert meta['step']['diagnostics']==last['fsi']
        for port, pressure in zip(meta['ports'], last['port_pressures_pa']):
            assert math.isclose(pressure,pressures[port['compartment']],rel_tol=1e-10,abs_tol=1e-5)
        for key in ('fsi_evaluations','network_evaluations','network_steps','network_attempts'):
            assert meta['usage'][key]==sum(step[key] for step in meta['steps'])
        mortar=meta['mortar_usage']; assert mortar['retry_reserved_work']==16*179_000_000
        assert mortar['admitted_work']==4*expected_steps*179_000_000
        assert mortar['admitted_work']+mortar['retry_reserved_work']<=mortar['maximum_work']
        assert meta['retry_reservations']['fsi_evaluations']==16
        volume_change=(cv-meta['initial_circuit_volume_m3'])+(fv-meta['initial_fluid_volume_m3'])
        assert abs(volume_change-last['cumulative_volume_change_m3'])<1e-18
        report[name]={'sha256':sha(data),'bytes':len(data),'time_s':ft,'fluid':fd,'solid':sd,'circulation':cd,
                      'cumulative_volume_change_m3':volume_change,'recorded_volume_change_m3':last['cumulative_volume_change_m3'],
                      'fsi_evaluations':meta['usage']['fsi_evaluations'],'retry_fsi_reservations':meta['retry_reservations']['fsi_evaluations'],
                      'mortar_work':mortar}
    report.update({'restart_bytes_equal':True,'numpy_version':np.__version__,
                   'scope':'Synthetic coplanar mortar fixture; checksum is not authentication and interface fingerprint requires a trusted template. No anatomical or clinical validation.'})
    Path(sys.argv[2]).write_text(json.dumps(report,sort_keys=True,indent=2)+'\n')
    print('independent joint checkpoint audit passed')


if __name__=='__main__': main()
