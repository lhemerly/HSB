#!/usr/bin/env python3
"""Independent array audit of the fixed synthetic selected-cut scale export."""
import hashlib
import json
import sys
from pathlib import Path

import numpy as np


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda: f.read(4 * 1024 * 1024), b''): h.update(b)
    return h.hexdigest()


def read(path, dtype, width):
    size = np.dtype(dtype).itemsize * width
    if path.stat().st_size % size: raise ValueError('truncated array: ' + path.name)
    return np.fromfile(path, dtype=dtype).reshape(-1, width)


def determinants(vertices, cells):
    p = vertices[cells]
    return np.abs(np.einsum('ij,ij->i', p[:, 1]-p[:, 0], np.cross(p[:, 2]-p[:, 0], p[:, 3]-p[:, 0]))) / 6.


def areas(vertices, faces):
    p = vertices[faces]
    return np.linalg.norm(np.cross(p[:, 1]-p[:, 0], p[:, 2]-p[:, 0]), axis=1) / 2.


def single_faces(vertices, cells):
    """Check incidence, opposite-side adjacency and face connectivity."""
    patterns = np.array([[1, 2, 3], [0, 2, 3], [0, 1, 3], [0, 1, 2]])
    faces = np.sort(cells[:, patterns].reshape(-1, 3), axis=1)
    order = np.lexsort((faces[:, 2], faces[:, 1], faces[:, 0]))
    faces = faces[order]
    change = np.r_[True, np.any(faces[1:] != faces[:-1], axis=1), True]
    offsets = np.flatnonzero(change)
    counts = np.diff(offsets)
    if np.any((counts != 1) & (counts != 2)): raise ValueError('nonmanifold face incidence')
    paired = offsets[:-1][counts == 2]
    left = order[paired]; right = order[paired+1]
    left_cells = left // 4; right_cells = right // 4
    triangle = vertices[faces[paired]]
    normal = np.cross(triangle[:,1]-triangle[:,0], triangle[:,2]-triangle[:,0])
    left_delta = vertices[cells[left_cells, left % 4]] - triangle[:,0]
    right_delta = vertices[cells[right_cells, right % 4]] - triangle[:,0]
    left_side = np.einsum('ij,ij->i', normal, left_delta)
    right_side = np.einsum('ij,ij->i', normal, right_delta)
    if not np.isfinite(left_side).all() or not np.isfinite(right_side).all() or np.any(left_side == 0) or np.any(right_side == 0) or np.any((left_side > 0) == (right_side > 0)):
        raise ValueError('same-side or degenerate adjacent cells')
    del triangle, normal, left_delta, right_delta, left_side, right_side
    parent = list(range(len(cells))); sizes = [1] * len(cells); components = len(cells)
    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]; i = parent[i]
        return i
    for a, b in zip(left_cells, right_cells):
        a = root(int(a)); b = root(int(b))
        if a != b:
            if sizes[a] < sizes[b]: a, b = b, a
            parent[b] = a; sizes[a] += sizes[b]; components -= 1
    if components != 1: raise ValueError('face-disconnected mesh')
    single = offsets[:-1][counts == 1]
    return faces[single], order[single] // 4


def ordered_faces(faces):
    f = np.sort(faces, axis=1)
    return f[np.lexsort((f[:, 2], f[:, 1], f[:, 0]))]


def main():
    if len(sys.argv) != 3: raise ValueError('usage: audit_selected_cut_scale <case-dir> <new-audit-file>')
    case, output = map(Path, sys.argv[1:])
    summary = json.loads((case/'summary.json').read_text()); n = summary['n']; cut = summary['cut_y_m']
    if summary['schema'] != 'selected-cut-scale-v1' or n not in (8, 16, 24, 44) or cut != .301234567 or summary['radius_m'] != .8 or summary['clinical_validation']:
        raise ValueError('unexpected fixture contract')
    sv = read(case/'source-vertices.f64', '<f8', 3); sc = read(case/'source-cells.u32', '<u4', 4)
    sb = read(case/'source-boundary.u32', '<u4', 4); selected = read(case/'selected.u32', '<u4', 1).ravel()
    pairs = read(case/'cap-pairs.u32', '<u4', 4)
    if len(sv) != summary['source_vertices'] or len(sc) != 42*n**3 or len(sc) != summary['source_cells'] or len(sb) != summary['source_boundary_faces'] or len(pairs) != summary['cap_pairs'] or not np.isfinite(sv).all() or np.any(sc >= len(sv)):
        raise ValueError('source dimensions')
    parent_v = determinants(sv, sc)
    if np.any(parent_v <= 0) or not np.isfinite(parent_v).all() or abs(float(parent_v.sum())-7.) > 7e-9:
        raise ValueError('source volume')
    p = sv[sc]; expected_selected = np.flatnonzero((p[:, :, 0] <= 1.+1e-14).all(axis=1) & (p[:, :, 1].min(axis=1) < cut) & (p[:, :, 1].max(axis=1) > cut))
    if not np.array_equal(selected, expected_selected) or len(selected) != 6*n*n:
        raise ValueError('selected cells mismatch')
    del p
    sf, owners = single_faces(sv, sc)
    if len(sf) != len(sb) or not np.array_equal(sf, np.sort(sb[:, :3], axis=1)) or not np.array_equal(owners, sb[:, 3]):
        raise ValueError('source boundary incidence mismatch')
    del sf, owners
    source_area = areas(sv, sb[:, :3]); boundary_area = np.zeros(len(sb)); parent_volume = np.zeros(len(sc)); parent_integral = np.zeros(len(sc)); parent_count = np.zeros(len(sc), dtype=np.int64)
    source_values = (np.arange(len(sv), dtype=np.int64)*17 % 23).astype(np.float64)-11.
    source_integral = parent_v * source_values[sc].sum(axis=1)/4.
    domains = []
    for i, desc in enumerate(summary['domains']):
        stem = f'domain-{i}'
        v = read(case/f'{stem}-vertices.f64','<f8',3); c = read(case/f'{stem}-cells.u32','<u4',4)
        parents = read(case/f'{stem}-parents.u32','<u4',1).ravel(); b = read(case/f'{stem}-boundary.u32','<u4',4)
        origins = read(case/f'{stem}-origins.u32','<u4',4); w = read(case/f'{stem}-weights.f64','<f8',4)
        if len(v)!=desc['vertices'] or len(c)!=desc['cells'] or len(b)!=desc['boundary_faces'] or len(parents)!=len(c) or len(origins)!=len(v) or len(w)!=len(v) or np.any(c>=len(v)) or np.any(parents>=len(sc)) or np.any(origins>=len(sv)) or not np.isfinite(v).all() or not np.isfinite(w).all() or np.any(w<0) or np.max(np.abs(w.sum(axis=1)-1))>1e-12:
            raise ValueError('output dimensions or provenance')
        reconstructed = (sv[origins]*w[:, :, None]).sum(axis=1)
        vertex_error = float(np.max(np.abs(reconstructed-v)))
        if vertex_error > 1e-12: raise ValueError('vertex reconstruction')
        del reconstructed
        original_ids = origins[c]; weight = w[c]; parent_ids = sc[parents]
        membership = (original_ids[:, :, :, None] == parent_ids[:, None, None, :]).any(axis=3)
        if np.any((weight != 0.) & ~membership): raise ValueError('cell vertex source not in parent')
        del original_ids, weight, parent_ids, membership
        vol = determinants(v, c)
        if np.any(vol<=0) or not np.isfinite(vol).all(): raise ValueError('invalid output volume')
        parent_volume += np.bincount(parents,weights=vol,minlength=len(sc)); parent_count += np.bincount(parents,minlength=len(sc))
        values = (source_values[origins]*w).sum(axis=1)
        parent_integral += np.bincount(parents,weights=vol*values[c].sum(axis=1)/4.,minlength=len(sc))
        nonselected = np.ones(len(sc),dtype=bool); nonselected[selected] = False
        whole = nonselected[parents]
        if np.any(np.sort(origins[c[whole],0],axis=1) != np.sort(sc[parents[whole]],axis=1)) or np.any(w[c[whole]] != np.array([1.,0.,0.,0.])):
            raise ValueError('unselected parent was modified')
        del values, nonselected, whole
        bf, _ = single_faces(v, c)
        if len(bf)!=len(b) or not np.array_equal(bf, ordered_faces(b[:,:3])):
            raise ValueError('output boundary incidence')
        del bf
        is_original = b[:,3] != np.iinfo(np.uint32).max
        if np.any(b[is_original,3]>=len(sb)): raise ValueError('boundary source index')
        boundary_area += np.bincount(b[is_original,3],weights=areas(v,b[is_original,:3]),minlength=len(sb))
        face_origins = origins[b[is_original,:3]]; face_weights = w[b[is_original,:3]]; src_faces = sb[b[is_original,3],:3]
        matches = (face_origins[:,:,:,None] == src_faces[:,None,None,:]).any(axis=3)
        if np.any((face_weights!=0.) & ~matches): raise ValueError('boundary source provenance')
        del face_origins,face_weights,src_faces,matches
        domains.append({'vertices':v,'cells':c,'boundary':b,'volume':float(vol.sum()),'vertex_error':vertex_error})
    if len(domains)!=2 or np.any(parent_count==0) or np.any(parent_count[np.setdiff1d(np.arange(len(sc)),selected)]!=1): raise ValueError('domain or parent coverage')
    per_parent_error = np.abs(parent_volume-parent_v)/parent_v
    p1_error = np.abs(parent_integral-source_integral)/(parent_v*np.maximum(1.,np.max(np.abs(source_values[sc]),axis=1)))
    boundary_error = np.abs(boundary_area-source_area)/source_area
    if np.max(per_parent_error)>1e-9 or np.max(p1_error)>1e-9 or np.max(boundary_error)>1e-9:
        raise ValueError('volume, P1, or boundary-area conservation')
    volumes = sorted(d['volume'] for d in domains)
    if abs(volumes[0]-cut)>1e-9 or abs(volumes[1]-(7.-cut))>7e-9: raise ValueError('analytic domain volumes')
    seen = set(); cap_area = 0.; flows = [0.,0.]; max_pressure_diff = 0.
    for pd,pf,nd,nf in pairs:
        pd,pf,nd,nf = map(int,(pd,pf,nd,nf))
        if pd>=2 or nd>=2 or pd==nd or pf>=len(domains[pd]['boundary']) or nf>=len(domains[nd]['boundary']) or (pd,pf) in seen or (nd,nf) in seen:
            raise ValueError('cap pair index')
        a=domains[pd]['boundary'][pf]; b=domains[nd]['boundary'][nf]
        if a[3]!=np.iinfo(np.uint32).max or b[3]!=np.iinfo(np.uint32).max: raise ValueError('cap pair source')
        ap=domains[pd]['vertices'][a[:3]]; bp=domains[nd]['vertices'][b[:3]]
        if sorted(map(tuple,ap)) != sorted(map(tuple,bp)) or np.max(np.abs(ap[:,1]-cut))>1e-12 or np.max(np.hypot(ap[:,0]-.5,ap[:,2]-.5))>=.8:
            raise ValueError('cap geometry')
        ac=np.cross(ap[1]-ap[0],ap[2]-ap[0])/2.; bc=np.cross(bp[1]-bp[0],bp[2]-bp[0])/2.
        if ac[1]>=0 or bc[1]<=0 or np.linalg.norm(ac+bc)>1e-12: raise ValueError('cap orientation')
        cap_area += np.linalg.norm(ac); flows[0]+=2*ac[1]; flows[1]+=2*bc[1]
        def pressure(x): return 100.+3*x[0]+5*x[1]-2*x[2]
        max_pressure_diff=max(max_pressure_diff,abs(pressure(ap.mean(axis=0))-pressure(bp.mean(axis=0))))
        seen.update(((pd,pf),(nd,nf)))
    cap_count = sum(int(np.count_nonzero(d['boundary'][:,3]==np.iinfo(np.uint32).max)) for d in domains)
    if len(seen)!=cap_count or abs(cap_area-1.)>1e-9 or max(abs(flows[0]+2),abs(flows[1]-2))>2e-9 or max(abs(flows[i]-summary['cap_flows_m3_s'][i]) for i in range(2))>2e-9 or max_pressure_diff>1e-10 or summary['max_cap_pressure_difference_pa']>1e-10:
        raise ValueError('cap pairing or field flow')
    files = sorted(p for p in case.iterdir() if p.is_file() and p.name!='audit.json')
    result={'schema':'selected-cut-scale-audit-v1','status':'passed','clinical_validation':False,'n':n,'source_cells':len(sc),'selected_cells':len(selected),'output_cells':sum(len(d['cells']) for d in domains),'domain_volumes':volumes,'cap_pairs':len(pairs),'cap_area_m2':cap_area,'cap_flows_m3_s':flows,'max_vertex_error_m':max(d['vertex_error'] for d in domains),'max_parent_volume_relative_error':float(np.max(per_parent_error)),'max_parent_p1_relative_error':float(np.max(p1_error)),'max_boundary_area_relative_error':float(np.max(boundary_error)),'max_cap_pressure_difference_pa':max_pressure_diff,'input_sha256':{p.name:sha(p) for p in files},'audit_script_sha256':sha(Path(__file__))}
    with output.open('x') as f: json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
    print(json.dumps({'n':n,'status':'passed','source_cells':len(sc),'output_cells':result['output_cells'],'cap_pairs':len(pairs)}))


if __name__ == '__main__': main()
