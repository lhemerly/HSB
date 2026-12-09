//! Pure-Rust bounded Wavefront OBJ fallback parser for tagged heart surface meshes.
//!
//! Ignores `mtllib` directives without performing any filesystem or network reads.

use crate::{
    Limits,
    heart_gltf::gltf_y_up_to_canonical,
    util::{finite, malformed, product},
};
use hemo_core::{Error, Result};
use hemo_geom::Point3;
use hemo_geom::heart::{CardiacSurfaceTag, TaggedTriangleMesh};
use serde::{Deserialize, Serialize};
use std::collections::HashSet;

/// Declared up-axis convention for incoming Wavefront `.obj` files.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum ObjUpAxis {
    #[default]
    ZUp,
    YUp,
}

/// Parse a bounded Wavefront `.obj` buffer into a coordinate-welded [`TaggedTriangleMesh`]
/// in canonical Z-up metres.
///
/// Tag priority per face: `usemtl` -> `g` -> `o`, mapped via [`CardiacSurfaceTag::from_blender_name`].
/// `mtllib` directives are ignored without any filesystem or network I/O.
pub fn parse_tagged_obj(
    bytes: &[u8],
    limits: &Limits,
    up_axis: ObjUpAxis,
) -> Result<TaggedTriangleMesh> {
    limits.check_input(bytes)?;
    let text = std::str::from_utf8(bytes).map_err(|_| malformed())?;

    let mut raw_vertices: Vec<Point3<f64>> = Vec::new();
    let mut raw_triangles: Vec<[u32; 3]> = Vec::new();
    let mut raw_face_tags: Vec<Option<CardiacSurfaceTag>> = Vec::new();

    let mut current_usemtl: Option<String> = None;
    let mut current_group: Option<String> = None;
    let mut current_object: Option<String> = None;

    let mut continued = String::new();
    for raw_line in text.lines() {
        let line = raw_line.trim_end_matches('\r');
        if let Some(stripped) = line.strip_suffix('\\') {
            continued.push_str(stripped);
            continued.push(' ');
            continue;
        }
        let full_line = if continued.is_empty() {
            line
        } else {
            continued.push_str(line);
            continued.as_str()
        };

        let trimmed = full_line.trim();
        if !trimmed.is_empty() && !trimmed.starts_with('#') {
            let (keyword, rest) = split_keyword(trimmed);
            match keyword {
                "v" => {
                    if raw_vertices.len() >= limits.vertices
                        || raw_vertices.len() >= u32::MAX as usize
                    {
                        return Err(Error::ResourceLimit("vertex count"));
                    }
                    let vbytes = product(raw_vertices.len() + 1, 24, limits.decoded_bytes)?;
                    if raw_triangles.len().saturating_mul(12)
                        > limits.decoded_bytes.saturating_sub(vbytes)
                    {
                        return Err(Error::ResourceLimit("decoded mesh size"));
                    }

                    let mut parts = rest.split_whitespace();
                    let x = parse_coord(parts.next())?;
                    let y = parse_coord(parts.next())?;
                    let z = parse_coord(parts.next())?;
                    if let Some(w_str) = parts.next() {
                        let w = parse_coord(Some(w_str))?;
                        if (w - 1.0).abs() > 1e-6 {
                            return Err(Error::Unsupported(
                                "non-unit homogeneous OBJ vertex weight",
                            ));
                        }
                    }
                    if parts.next().is_some() {
                        return Err(malformed());
                    }
                    let p = Point3::new(x, y, z);
                    let canon = match up_axis {
                        ObjUpAxis::ZUp => p,
                        ObjUpAxis::YUp => gltf_y_up_to_canonical(p),
                    };
                    raw_vertices.push(canon);
                }
                "f" => {
                    let tokens: Vec<&str> = rest.split_whitespace().collect();
                    if tokens.len() < 3 || tokens.len() > 4096 {
                        return Err(Error::ResourceLimit("polygon vertex count"));
                    }
                    let mut indices = Vec::with_capacity(tokens.len());
                    let mut unique = HashSet::with_capacity(tokens.len());
                    for token in tokens {
                        let idx = parse_face_vertex_index(token, raw_vertices.len())?;
                        if !unique.insert(idx) {
                            return Err(malformed());
                        }
                        indices.push(idx);
                    }
                    let tag = resolve_face_tag(
                        current_usemtl.as_deref(),
                        current_group.as_deref(),
                        current_object.as_deref(),
                    );
                    for k in 1..indices.len() - 1 {
                        if raw_triangles.len() >= limits.triangles {
                            return Err(Error::ResourceLimit("triangle count"));
                        }
                        let tbytes = product(raw_triangles.len() + 1, 12, limits.decoded_bytes)?;
                        if raw_vertices.len().saturating_mul(24)
                            > limits.decoded_bytes.saturating_sub(tbytes)
                        {
                            return Err(Error::ResourceLimit("decoded mesh size"));
                        }
                        raw_triangles.push([indices[0], indices[k], indices[k + 1]]);
                        raw_face_tags.push(tag);
                    }
                }
                "usemtl" => {
                    let name = rest.trim();
                    current_usemtl = (!name.is_empty()).then(|| name.to_string());
                }
                "g" => {
                    let name = rest.trim();
                    current_group = (!name.is_empty()).then(|| name.to_string());
                }
                "o" => {
                    let name = rest.trim();
                    current_object = (!name.is_empty()).then(|| name.to_string());
                }
                // Intentionally ignore mtllib without touching filesystem/network,
                // and ignore non-topological OBJ attributes cleanly.
                "mtllib" | "vt" | "vn" | "vp" | "s" | "l" | "p" | "usemap" | "mg" | "lod" => {}
                _ => return Err(malformed()),
            }
        }

        continued.clear();
    }

    if !continued.trim().is_empty() {
        return Err(malformed());
    }

    TaggedTriangleMesh::from_raw_parts(raw_vertices, raw_triangles, raw_face_tags)
}

fn split_keyword(line: &str) -> (&str, &str) {
    match line.find(char::is_whitespace) {
        Some(idx) => (&line[..idx], line[idx..].trim_start()),
        None => (line, ""),
    }
}

fn parse_coord(token: Option<&str>) -> Result<f64> {
    let s = token.ok_or_else(malformed)?;
    finite(s.parse::<f64>().map_err(|_| malformed())?)
}

fn parse_face_vertex_index(token: &str, vertex_count: usize) -> Result<u32> {
    let mut slash_parts = token.split('/');
    let v_str = slash_parts.next().ok_or_else(malformed)?;
    if v_str.is_empty() {
        return Err(malformed());
    }
    let v_idx: isize = v_str.parse().map_err(|_| malformed())?;

    // Validate optional vt and vn slots are integers when present (max 3 slash components)
    for _ in 0..2 {
        if let Some(part) = slash_parts.next()
            && !part.is_empty()
        {
            let _: isize = part.parse().map_err(|_| malformed())?;
        }
    }
    if slash_parts.next().is_some() {
        return Err(malformed());
    }

    let zero_based = if v_idx > 0 {
        (v_idx as usize).checked_sub(1).ok_or_else(malformed)?
    } else if v_idx < 0 {
        let abs = v_idx.checked_neg().ok_or_else(malformed)? as usize;
        vertex_count.checked_sub(abs).ok_or_else(malformed)?
    } else {
        return Err(malformed());
    };

    if zero_based >= vertex_count {
        return Err(malformed());
    }
    u32::try_from(zero_based).map_err(|_| Error::ResourceLimit("vertex index representation"))
}

fn match_name(name: &str) -> Option<CardiacSurfaceTag> {
    CardiacSurfaceTag::from_blender_name(name).or_else(|| {
        name.split_whitespace()
            .find_map(CardiacSurfaceTag::from_blender_name)
    })
}

fn resolve_face_tag(
    usemtl: Option<&str>,
    group: Option<&str>,
    object: Option<&str>,
) -> Option<CardiacSurfaceTag> {
    usemtl
        .and_then(match_name)
        .or_else(|| group.and_then(match_name))
        .or_else(|| object.and_then(match_name))
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_geom::heart::validate_heart_model;

    #[test]
    fn parses_obj_with_usemtl_group_object_priority_negative_indices_polygons_and_ignores_mtllib() {
        let obj = "\
# Blender heart test
mtllib /nonexistent/secret_path.mtl
o base
v 0.0 0.0 0.0
v 0.06 0.0 0.0
v 0.0 0.06 0.0
v 0.0 0.0 0.08 1.0
v 0.06 0.0 0.08
v 0.0 0.06 0.08
vn 0 0 1
vt 0.5 0.5
s off
usemtl LV-Endo.001
f 1/1/1 3//1 2/1/1
usemtl Material.999
g base
f -3 -2 -1
usemtl epi
f 1 2 5 4
f 2 3 6 5
f 3 1 4 6
";
        let mesh = parse_tagged_obj(obj.as_bytes(), &Limits::default(), ObjUpAxis::ZUp)
            .expect("parse valid obj");
        assert_eq!(mesh.vertices().len(), 6);
        // 1 tri (lv_endo) + 1 tri (base) + 3 quads (6 tris epi) = 8 tris
        assert_eq!(mesh.triangles().len(), 8);
        assert_eq!(
            mesh.face_tags(),
            &[
                Some(CardiacSurfaceTag::LvEndo),
                Some(CardiacSurfaceTag::Base),
                Some(CardiacSurfaceTag::Epi),
                Some(CardiacSurfaceTag::Epi),
                Some(CardiacSurfaceTag::Epi),
                Some(CardiacSurfaceTag::Epi),
                Some(CardiacSurfaceTag::Epi),
                Some(CardiacSurfaceTag::Epi),
            ]
        );
        let report = validate_heart_model(&mesh);
        assert!(report.topology.watertight);
        assert!(report.topology.manifold);
        assert!(report.topology.outward_normals);
    }

    #[test]
    fn converts_y_up_obj_to_canonical_z_up() {
        let obj = "\
usemtl epi
v 0.0 0.08 0.0
v 0.05 0.0 0.0
v 0.0 0.0 -0.05
f 1 2 3
";
        let mesh = parse_tagged_obj(obj.as_bytes(), &Limits::default(), ObjUpAxis::YUp)
            .expect("parse y-up obj");
        // (0, 0.08, 0) -> (0, 0, 0.08)
        assert!((mesh.vertices()[0] - Point3::new(0.0, 0.0, 0.08)).norm() < 1e-15);
        // (0, 0, -0.05) -> (0, 0.05, 0)
        assert!((mesh.vertices()[2] - Point3::new(0.0, 0.05, 0.0)).norm() < 1e-15);
    }

    #[test]
    fn rejects_underflowing_negative_indices_and_enforces_limits() {
        let bad_neg = "v 0 0 0\nv 1 0 0\nv 0 1 0\nf -1 -2 -4\n";
        assert!(parse_tagged_obj(bad_neg.as_bytes(), &Limits::default(), ObjUpAxis::ZUp).is_err());

        let zero_idx = "v 0 0 0\nv 1 0 0\nv 0 1 0\nf 0 1 2\n";
        assert!(parse_tagged_obj(zero_idx.as_bytes(), &Limits::default(), ObjUpAxis::ZUp).is_err());

        let limits = Limits {
            triangles: 1,
            ..Limits::default()
        };
        let two_tris = "v 0 0 0\nv 1 0 0\nv 0 1 0\nv 0 0 1\nf 1 2 3\nf 1 2 4\n";
        let err = parse_tagged_obj(two_tris.as_bytes(), &limits, ObjUpAxis::ZUp)
            .expect_err("triangle limit must fail");
        assert!(matches!(err, Error::ResourceLimit(_)));
    }
}
