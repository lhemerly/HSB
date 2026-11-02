#!/usr/bin/env python3
"""Independent fiber binding, PK2 contraction root and active Piola tensor."""
from pathlib import Path
import numpy as np
import xml.etree.ElementTree as ET
from audit_native_solid_patch import sha, source_mesh
from vtk_inline_reference import InlineVtk


def cell_vectors(raw,name):
    assert b'<!DOCTYPE' not in raw.upper() and b'<!ENTITY' not in raw.upper()
    root=ET.fromstring(raw);piece=root.find('./UnstructuredGrid/Piece')
    nodes=[n for n in piece.findall('./CellData/DataArray') if n.get('Name')==name]
    assert len(nodes)==1 and nodes[0].get('NumberOfComponents')=='3'
    if nodes[0].get('format','ascii')=='ascii':
        value=np.fromstring(nodes[0].text,sep=' ',dtype=float).reshape(-1,3)
    else:value=InlineVtk(raw).array('CellData',name).astype(float)
    assert value.shape==(int(piece.get('NumberOfCells')),3) and np.isfinite(value).all()
    return value


def held_stretches(tension,modulus,poisson,axis):
    mu=modulus/(2*(1+poisson));bulk=modulus/(3*(1-2*poisson))
    # Equilibrium is P_passive + T F f0 (x) f0 = 0. For f0 along x,
    # J^2=1-2*T*lambda_x^2/(3*K), and
    # lambda_x^3*(1+(T/mu)*J^(2/3))=J.
    lo,hi=1e-10,min(1.,np.sqrt(3*bulk/(2*tension))*(1-1e-12))
    for _ in range(180):
        axial=(lo+hi)/2;jacobian=np.sqrt(1-2*tension*axial*axial/(3*bulk))
        residual=axial**3*(1+tension/mu*jacobian**(2/3))-jacobian
        if residual<0:lo=axial
        else:hi=axial
    axial=(lo+hi)/2;jacobian=np.sqrt(1-2*tension*axial*axial/(3*bulk))
    stretches=np.full(3,np.sqrt(jacobian/axial));stretches[axis]=axial
    return stretches


def coefficient(case,time):
    active=case['active_fiber_stress']
    return active['peak_second_piola_stress_pa']*min(max(time/active['ramp_seconds'],0.),1.)


def active_piola(f,fibers,tension):
    current=np.einsum('eij,ej->ei',f,fibers)
    return tension*np.einsum('ei,ej->eij',current,fibers)


def fibers_for_case(source,case,cells):
    spec=case['active_fiber_stress']['fibers']
    if spec['type']=='uniform_lps':fibers=np.tile(np.asarray(spec['direction'],dtype=float),(len(cells),1))
    else:
        assert spec['type']=='mesh_cell_data_lps'
        fibers=cell_vectors(source,spec['array'])
    assert fibers.shape==(len(cells),3) and np.isfinite(fibers).all()
    assert np.max(np.abs(np.linalg.norm(fibers,axis=1)-1))<=1e-6
    return fibers


def binding_audit(run,case,record,points,cells):
    source=(run/'source.vtu').read_bytes();fibers=fibers_for_case(source,case,cells)
    binding=record['fiber_binding'];assert binding['basis']=='LPS' and binding['normalization_performed'] is False
    assert binding['source']==case['active_fiber_stress']['fibers'] and binding['vectors']==len(cells)
    assert binding['source_mesh_sha256']==sha(source)==record['source_mesh_sha256']
    assert binding['ordered_f64_le_sha256']==sha(fibers.astype('<f8').tobytes())
    raw=(run/'native/mesh.vtu').read_bytes()
    assert sha(raw)==next(v['sha256'] for v in record['inputs'] if v['file']=='native/mesh.vtu')
    native_points,_=source_mesh(raw)
    assert np.array_equal(native_points,points)
    assert np.array_equal(cell_vectors(raw,'FIB_DIR'),fibers)
    series=(run/'native/active-fiber-stress.dat').read_bytes();lines=series.decode().splitlines()
    assert [int(v) for v in lines[0].split()]==[2,1]
    d=case['dynamics'];a=case['active_fiber_stress'];delay=d['time_step_seconds']/3
    assert np.array_equal(np.array([[float(v) for v in line.split()] for line in lines[1:]]),[[delay,0.],[a['ramp_seconds']+delay,a['peak_second_piola_stress_pa']]])
    assert sha(series)==next(v['sha256'] for v in record['inputs'] if v['file']=='native/active-fiber-stress.dat')
    return fibers
