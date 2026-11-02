#!/usr/bin/env python3
"""Independent source-cell binding and field checks for external lifeX examples."""
from pathlib import Path
import numpy as np
from audit_native_solid_patch import sha
from vtk_inline_reference import InlineVtk


def gmsh_tetrahedra(path,scale):
    raw=path.read_bytes();assert 0<len(raw)<=100_000_000
    text=raw.decode()
    if text.startswith('$MeshFormat\n2.2 0 8\n'):
        lines=text.split('$Nodes\n',1)[1].split('$EndNodes',1)[0].splitlines();count=int(lines[0]);assert len(lines)==count+1
        points={}
        for line in lines[1:]:
            row=line.split();assert len(row)==4;tag=int(row[0]);assert tag not in points;points[tag]=[float(v)*scale for v in row[1:]]
        tags=sorted(points);indices={tag:i for i,tag in enumerate(tags)}
        xyz=np.asarray([points[t] for t in tags]);assert np.isfinite(xyz).all()
        lines=text.split('$Elements\n',1)[1].split('$EndElements',1)[0].splitlines();count=int(lines[0]);assert len(lines)==count+1;cells=[];seen=set()
        for line in lines[1:]:
            row=[int(v) for v in line.split()];assert len(row)>=3 and row[0] not in seen and row[2]>=0;seen.add(row[0])
            if row[1]==4:
                vertices=row[3+row[2]:];assert len(vertices)==4;cells.append([indices[t] for t in vertices])
        assert cells
        return xyz,np.asarray(cells,dtype=np.int64),sha(raw)
    assert text.startswith('$MeshFormat\n4.1 0 8\n')
    lines=text.split('$Nodes\n',1)[1].split('$EndNodes',1)[0].split();it=iter(lines)
    blocks,count,_,_=[int(next(it)) for _ in range(4)];points={}
    for _ in range(blocks):
        dim,_,parametric,n=[int(next(it)) for _ in range(4)]
        assert 0<=dim<=3 and parametric in [0,1]
        tags=[int(next(it)) for _ in range(n)]
        for tag in tags:
            assert tag not in points
            points[tag]=[float(next(it))*scale for _ in range(3)]
            for _ in range(dim*parametric):next(it)
    assert len(points)==count and next(it,None) is None
    tags=sorted(points);indices={tag:i for i,tag in enumerate(tags)};xyz=np.asarray([points[t] for t in tags]);assert np.isfinite(xyz).all()
    lines=text.split('$Elements\n',1)[1].split('$EndElements',1)[0].splitlines();head=[int(v) for v in lines[0].split()];i=1;cells=[];seen=set();elements=0
    for _ in range(head[0]):
        dim,_,kind,n=[int(v) for v in lines[i].split()];i+=1
        for _ in range(n):
            row=[int(v) for v in lines[i].split()];i+=1;elements+=1
            assert row[0] not in seen;seen.add(row[0])
            if dim==3:
                assert kind==4 and len(row)==5
                cells.append([indices[t] for t in row[1:]])
    assert i==len(lines) and elements==head[1] and cells
    return xyz,np.asarray(cells,dtype=np.int64),sha(raw)


def audit(mesh,vtu,scale=0.001,expected_axis=None,slab=False,include_field=False):
    points,cells,source_sha=gmsh_tetrahedra(mesh,scale);raw=vtu.read_bytes()
    # deal.II writes an entire array as one compressed block; explicitly admit
    # a larger block while retaining finite input/decoded/decompression budgets.
    rd=InlineVtk(raw,maximum_block_bytes=64_000_000,maximum_compressed_block_bytes=65_000_000)
    xyz=rd.array('Points').astype(float);outcells=rd.array('Cells','connectivity').reshape(-1,4)
    assert xyz.ndim==2 and xyz.shape[1]==3 and len(xyz)>0 and np.isfinite(xyz).all()
    assert len(outcells)>0 and np.all(outcells>=0) and np.all(outcells<len(xyz))
    assert np.all(np.diff(np.sort(cells,axis=1),axis=1)>0)
    assert np.all(np.diff(np.sort(outcells,axis=1),axis=1)>0)
    assert np.all(rd.array('Cells','types')==10) and np.array_equal(rd.array('Cells','offsets'),np.arange(1,len(outcells)+1)*4)
    # Native PVTU coordinates are Float32. Match that exact representation,
    # reject collisions and require a complete source-cell bijection.
    keys=lambda p:tuple(np.asarray(p,dtype='<f4').view('<u4').tolist())
    pointmap={keys(p):i for i,p in enumerate(points)};assert len(pointmap)==len(points)
    mapped=np.asarray([pointmap[keys(p)] for p in xyz]);assert np.array_equal(xyz,points[mapped].astype(np.float32).astype(float))
    source={tuple(sorted(map(int,c))):i for i,c in enumerate(cells)};assert len(source)==len(cells)
    cellmap=np.asarray([source[tuple(sorted(map(int,mapped[c])))] for c in outcells]);assert len(cellmap)==len(cells) and len(set(cellmap.tolist()))==len(cells)
    fields={name:rd.array('PointData',name).astype(float).reshape(-1,3) for name in ['f0','s0','n0']}
    assert all(f.shape==xyz.shape and np.isfinite(f).all() for f in fields.values())
    norms={name:float(np.max(np.abs(np.linalg.norm(f,axis=1)-1))) for name,f in fields.items()}
    orthogonality=max(float(np.max(np.abs(np.einsum('ij,ij->i',fields[a],fields[b])))) for a,b in [('f0','s0'),('f0','n0'),('s0','n0')])
    checks={'unit_directions':max(norms.values())<=2e-6,'orthogonal_frame':orthogonality<=2e-6,'exact_source_cell_bijection':True}
    result={'schema':'heart-external-fiber-field-audit-v1','source_vertices':len(points),'source_tetrahedra':len(cells),'native_patch_vertices':len(xyz),'coordinate_binding':'exact source Float32 representation; collisions reject; canonical source-cell bijection, no registration or nearest-point match','maximum_unit_norm_errors':norms,'maximum_frame_dot_product':orthogonality,'source_mesh_sha256':source_sha,'native_vtu_sha256':sha(raw)}
    if expected_axis is not None:
        axis=np.asarray(expected_axis,dtype=float);assert np.isclose(np.linalg.norm(axis),1.)
        error=float(np.max(np.abs(1-np.abs(fields['f0']@axis))));checks['analytical_director']=error<=2e-6;result['maximum_unsigned_axis_error']=error
    if slab:
        phi=rd.array('PointData','phi').ravel();psi=rd.array('PointData','psi').ravel()
        ephi=float(np.max(np.abs(phi-(1-xyz[:,1]/.003))));epsi=float(np.max(np.abs(psi-xyz[:,2]/.007)))
        checks['affine_harmonic_fields']=max(ephi,epsi)<=2e-6;result['maximum_harmonic_errors']={'phi':ephi,'psi':epsi}
    nodal=fields['f0'][outcells].mean(1);length=np.linalg.norm(nodal,axis=1);assert np.isfinite(length).all() and np.all(length>1e-8)
    unit=nodal/length[:,None];ordered=np.empty_like(unit);ordered[cellmap]=unit
    ordered_length=np.empty_like(length);ordered_length[cellmap]=length
    result['centroid_field_conversion']={'interpolation':'P1 nodal f0 at each native tetrahedron centroid; explicit normalization; reorder to original source cells','minimum_interpolated_norm':float(length.min()),'cells_below_norm_0_25':int(np.sum(length<.25)),'cells_below_norm_0_5':int(np.sum(length<.5)),'quality_scope':'Vector-cancellation diagnostic; not a probability or calibrated anatomical uncertainty. Low values require field/mesh review.','normalization_performed':True,'ordered_f64_le_sha256':sha(ordered.astype('<f8').tobytes())}
    result['checks']=checks;result['passed']=all(checks.values());result['scope']='Exact source binding and scoped director checks; no patient microstructure or clinical validation.'
    return (result,points,cells,ordered,ordered_length) if include_field else result
