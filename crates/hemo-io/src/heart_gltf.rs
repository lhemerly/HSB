//! Pure-Rust tagged binary `.glb` / glTF 2.0 importer and exporter for the
//! Blender-compatible heart geometry contract v1.

use crate::{
    Limits,
    util::{Endian, base64_decode, finite, malformed, product, slice},
};
use hemo_core::{Error, Result};
use hemo_geom::Point3;
use hemo_geom::heart::{CardiacSurfaceTag, TaggedTriangleMesh};
use nalgebra::{Matrix4, Quaternion, UnitQuaternion, Vector3};
use serde::Deserialize;
use serde_json::{Map, Value, json};
use std::{
    borrow::Cow,
    collections::{BTreeMap, HashMap},
};

/// Convert a point from glTF 2.0 right-handed Y-up metres to `heart` canonical Z-up metres.
///
/// Blender Z-up `(x, y, z)` exports to glTF Y-up as `(x, z, -y)`, so the exact
/// right-handed inverse rotation (+90 deg around +X, det = +1) is `(x, -z, y)`.
#[inline]
pub fn gltf_y_up_to_canonical(p: Point3<f64>) -> Point3<f64> {
    Point3::new(p.x, -p.z, p.y)
}

/// Convert a point from `heart` canonical Z-up metres to glTF 2.0 right-handed Y-up metres.
#[inline]
pub fn canonical_to_gltf_y_up(p: Point3<f64>) -> Point3<f64> {
    Point3::new(p.x, p.z, -p.y)
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Document {
    asset: Asset,
    scene: Option<usize>,
    #[serde(default)]
    scenes: Vec<Scene>,
    #[serde(default)]
    nodes: Vec<Node>,
    #[serde(default)]
    meshes: Vec<Mesh>,
    #[serde(default)]
    materials: Vec<Material>,
    #[serde(default)]
    buffers: Vec<Buffer>,
    #[serde(default)]
    buffer_views: Vec<View>,
    #[serde(default)]
    accessors: Vec<Accessor>,
    #[serde(default)]
    extensions_required: Vec<String>,
    #[serde(default)]
    animations: Vec<serde::de::IgnoredAny>,
    #[serde(default)]
    images: Vec<Image>,
}

#[derive(Deserialize)]
struct Asset {
    version: String,
    #[serde(rename = "minVersion")]
    min_version: Option<String>,
}

#[derive(Deserialize)]
struct Scene {
    #[serde(default)]
    nodes: Vec<usize>,
}

#[derive(Deserialize)]
struct Image {
    uri: Option<String>,
}

#[derive(Deserialize)]
struct Material {
    name: Option<String>,
}

#[derive(Deserialize)]
struct Node {
    name: Option<String>,
    mesh: Option<usize>,
    skin: Option<usize>,
    matrix: Option<[f64; 16]>,
    translation: Option<[f64; 3]>,
    rotation: Option<[f64; 4]>,
    scale: Option<[f64; 3]>,
    #[serde(default)]
    children: Vec<usize>,
}

#[derive(Deserialize)]
struct Mesh {
    name: Option<String>,
    primitives: Vec<Primitive>,
}

#[derive(Deserialize)]
struct Primitive {
    attributes: BTreeMap<String, usize>,
    indices: Option<usize>,
    material: Option<usize>,
    mode: Option<u32>,
    #[serde(default)]
    targets: Vec<serde::de::IgnoredAny>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Buffer {
    byte_length: usize,
    uri: Option<String>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct View {
    buffer: usize,
    #[serde(default)]
    byte_offset: usize,
    byte_length: usize,
    byte_stride: Option<usize>,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct Accessor {
    buffer_view: Option<usize>,
    #[serde(default)]
    byte_offset: usize,
    component_type: u32,
    count: usize,
    #[serde(rename = "type")]
    kind: String,
    #[serde(default)]
    normalized: bool,
    sparse: Option<Sparse>,
}

#[derive(Deserialize)]
struct Sparse {
    count: usize,
    indices: SparseIndices,
    values: SparseValues,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct SparseIndices {
    buffer_view: usize,
    #[serde(default)]
    byte_offset: usize,
    component_type: u32,
}

#[derive(Deserialize)]
#[serde(rename_all = "camelCase")]
struct SparseValues {
    buffer_view: usize,
    #[serde(default)]
    byte_offset: usize,
}

/// Import a binary `.glb` or embedded-URI JSON `.gltf` 2.0 buffer into a welded [`TaggedTriangleMesh`]
/// in canonical Z-up metres.
pub fn import_tagged_glb(bytes: &[u8], limits: &Limits) -> Result<TaggedTriangleMesh> {
    limits.check_input(bytes)?;
    let (json_bytes, bin_chunk) = if bytes.starts_with(b"glTF") {
        glb_chunks(bytes)?
    } else {
        (bytes, None)
    };
    let doc: Document = serde_json::from_slice(json_bytes).map_err(|_| malformed())?;
    if doc.asset.version != "2.0" || doc.asset.min_version.as_deref().is_some_and(|v| v != "2.0") {
        return Err(Error::Unsupported("glTF version"));
    }
    if !doc.extensions_required.is_empty() || !doc.animations.is_empty() {
        return Err(Error::Unsupported("glTF required extensions or animation"));
    }
    if doc.images.iter().any(|image| {
        image
            .uri
            .as_ref()
            .is_some_and(|uri| !uri.starts_with("data:"))
    }) {
        return Err(Error::Unsupported("external glTF image resource"));
    }
    if doc.nodes.len() > 100_000
        || doc.meshes.len() > 100_000
        || doc.accessors.len() > 100_000
        || doc.materials.len() > 100_000
    {
        return Err(Error::ResourceLimit("glTF object count"));
    }

    let mut buffers = Vec::with_capacity(doc.buffers.len());
    let mut decoded = 0usize;
    for (i, buffer) in doc.buffers.iter().enumerate() {
        let remaining = limits.decoded_bytes.saturating_sub(decoded);
        if buffer.byte_length > remaining {
            return Err(Error::ResourceLimit("glTF decoded buffers"));
        }
        let data = match &buffer.uri {
            None if i == 0 => Cow::Borrowed(bin_chunk.ok_or_else(malformed)?),
            Some(uri) => {
                let encoded = uri
                    .strip_prefix("data:application/octet-stream;base64,")
                    .or_else(|| uri.strip_prefix("data:application/gltf-buffer;base64,"))
                    .ok_or(Error::Unsupported(
                        "external or unsupported glTF buffer URI",
                    ))?;
                Cow::Owned(base64_decode(encoded.as_bytes(), remaining)?)
            }
            _ => return Err(malformed()),
        };
        if data.len() < buffer.byte_length || data.len() > buffer.byte_length + 3 {
            return Err(malformed());
        }
        decoded = decoded
            .checked_add(data.len())
            .ok_or(Error::ResourceLimit("glTF decoded buffers"))?;
        if decoded > limits.decoded_bytes {
            return Err(Error::ResourceLimit("glTF decoded buffers"));
        }
        buffers.push(data);
    }

    let reader = AccessorReader {
        doc: &doc,
        buffers: &buffers,
        limit: limits.decoded_bytes,
    };

    let mut raw_vertices = Vec::new();
    let mut raw_triangles = Vec::new();
    let mut raw_face_tags = Vec::new();

    if doc.nodes.is_empty() && doc.scenes.is_empty() {
        for mesh in &doc.meshes {
            append_mesh(
                mesh,
                None,
                &doc,
                &reader,
                Matrix4::identity(),
                limits,
                &mut raw_vertices,
                &mut raw_triangles,
                &mut raw_face_tags,
            )?;
        }
    } else {
        let scene_idx = doc.scene.unwrap_or(0);
        if doc.scene.is_none() && doc.scenes.len() != 1 {
            return Err(Error::InvalidInput(
                "glTF needs an unambiguous default scene",
            ));
        }
        let scene = doc.scenes.get(scene_idx).ok_or_else(malformed)?;
        let mut visited = vec![false; doc.nodes.len()];
        let mut stack: Vec<_> = scene
            .nodes
            .iter()
            .rev()
            .map(|&node| (node, Matrix4::<f64>::identity(), 0usize))
            .collect();
        while let Some((index, parent, depth)) = stack.pop() {
            if depth > 256 {
                return Err(Error::ResourceLimit("glTF node depth"));
            }
            let node = doc.nodes.get(index).ok_or_else(malformed)?;
            if visited[index] {
                return Err(Error::InvalidInput("glTF node cycle or multiple parents"));
            }
            visited[index] = true;
            if node.skin.is_some() {
                return Err(Error::Unsupported("skinned glTF anatomy"));
            }
            let matrix = parent * node_transform(node)?;
            if matrix.iter().any(|v| !v.is_finite()) {
                return Err(malformed());
            }
            if let Some(mesh_idx) = node.mesh {
                let mesh = doc.meshes.get(mesh_idx).ok_or_else(malformed)?;
                append_mesh(
                    mesh,
                    node.name.as_deref(),
                    &doc,
                    &reader,
                    matrix,
                    limits,
                    &mut raw_vertices,
                    &mut raw_triangles,
                    &mut raw_face_tags,
                )?;
            }
            for &child in node.children.iter().rev() {
                stack.push((child, matrix, depth + 1));
            }
        }
    }

    TaggedTriangleMesh::from_raw_parts(raw_vertices, raw_triangles, raw_face_tags)
}

#[allow(clippy::too_many_arguments)]
fn append_mesh(
    mesh: &Mesh,
    node_name: Option<&str>,
    doc: &Document,
    reader: &AccessorReader<'_>,
    matrix: Matrix4<f64>,
    limits: &Limits,
    raw_vertices: &mut Vec<Point3<f64>>,
    raw_triangles: &mut Vec<[u32; 3]>,
    raw_face_tags: &mut Vec<Option<CardiacSurfaceTag>>,
) -> Result<()> {
    let determinant = matrix.fixed_view::<3, 3>(0, 0).determinant();
    if !determinant.is_finite() || determinant == 0.0 {
        return Err(malformed());
    }
    for primitive in &mesh.primitives {
        if !primitive.targets.is_empty() {
            return Err(Error::Unsupported("glTF morph targets"));
        }
        let mat_name = match primitive.material {
            Some(idx) => doc
                .materials
                .get(idx)
                .ok_or_else(malformed)?
                .name
                .as_deref(),
            None => None,
        };
        let tag = mat_name
            .and_then(CardiacSurfaceTag::from_blender_name)
            .or_else(|| node_name.and_then(CardiacSurfaceTag::from_blender_name))
            .or_else(|| {
                mesh.name
                    .as_deref()
                    .and_then(CardiacSurfaceTag::from_blender_name)
            });

        let position = *primitive.attributes.get("POSITION").ok_or_else(malformed)?;
        let accessor = doc.accessors.get(position).ok_or_else(malformed)?;
        if accessor.component_type != 5126 || accessor.kind != "VEC3" || accessor.normalized {
            return Err(Error::Unsupported("glTF position accessor"));
        }

        let new_vertex_count = raw_vertices
            .len()
            .checked_add(accessor.count)
            .ok_or(Error::ResourceLimit("vertex count"))?;
        if new_vertex_count > limits.vertices || new_vertex_count > u32::MAX as usize {
            return Err(Error::ResourceLimit("vertex count"));
        }
        let vbytes = product(new_vertex_count, 24, limits.decoded_bytes)?;
        if raw_triangles.len().saturating_mul(12) > limits.decoded_bytes.saturating_sub(vbytes) {
            return Err(Error::ResourceLimit("decoded mesh size"));
        }

        let positions = reader.read(position, 3)?;
        let base = u32::try_from(raw_vertices.len())
            .map_err(|_| Error::ResourceLimit("vertex index representation"))?;
        for xyz in positions.as_chunks::<3>().0.iter() {
            let p_gltf = matrix.transform_point(&Point3::new(xyz[0], xyz[1], xyz[2]));
            if p_gltf.iter().any(|v| !v.is_finite()) {
                return Err(malformed());
            }
            raw_vertices.push(gltf_y_up_to_canonical(p_gltf));
        }

        let indices = if let Some(index) = primitive.indices {
            let a = doc.accessors.get(index).ok_or_else(malformed)?;
            if a.kind != "SCALAR" || !matches!(a.component_type, 5121 | 5123 | 5125) || a.normalized
            {
                return Err(malformed());
            }
            if a.count > limits.triangles.saturating_mul(3) {
                return Err(Error::ResourceLimit("glTF index count"));
            }
            reader
                .read(index, 1)?
                .into_iter()
                .map(|v| v as u32)
                .collect::<Vec<_>>()
        } else {
            (0..accessor.count as u32).collect()
        };
        if indices.iter().any(|&i| i as usize >= accessor.count) {
            return Err(malformed());
        }

        let mut push_face = |mut f: [u32; 3]| -> Result<()> {
            if raw_triangles.len() >= limits.triangles {
                return Err(Error::ResourceLimit("triangle count"));
            }
            let tbytes = product(raw_triangles.len() + 1, 12, limits.decoded_bytes)?;
            if raw_vertices.len().saturating_mul(24) > limits.decoded_bytes.saturating_sub(tbytes) {
                return Err(Error::ResourceLimit("decoded mesh size"));
            }
            for idx in &mut f {
                *idx = idx.checked_add(base).ok_or_else(malformed)?;
            }
            if determinant < 0.0 {
                f.swap(1, 2);
            }
            raw_triangles.push(f);
            raw_face_tags.push(tag);
            Ok(())
        };

        match primitive.mode.unwrap_or(4) {
            4 if indices.len().is_multiple_of(3) => {
                for f in indices.as_chunks::<3>().0.iter() {
                    push_face([f[0], f[1], f[2]])?;
                }
            }
            5 if indices.len() >= 3 => {
                for (i, f) in indices.windows(3).enumerate() {
                    if f[0] != f[1] && f[1] != f[2] && f[0] != f[2] {
                        push_face(if i % 2 == 0 {
                            [f[0], f[1], f[2]]
                        } else {
                            [f[1], f[0], f[2]]
                        })?;
                    }
                }
            }
            6 if indices.len() >= 3 => {
                for f in indices[1..].windows(2) {
                    push_face([indices[0], f[0], f[1]])?;
                }
            }
            _ => {
                return Err(Error::Unsupported(
                    "glTF primitive mode or invalid triangle count",
                ));
            }
        }
    }
    Ok(())
}

fn glb_chunks(bytes: &[u8]) -> Result<(&[u8], Option<&[u8]>)> {
    if slice(bytes, 0, 4)? != b"glTF"
        || Endian::Little.u32(slice(bytes, 4, 4)?)? != 2
        || Endian::Little.u32(slice(bytes, 8, 4)?)? as usize != bytes.len()
    {
        return Err(malformed());
    }
    let mut offset = 12;
    let mut json = None;
    let mut bin = None;
    while offset < bytes.len() {
        let size = Endian::Little.u32(slice(bytes, offset, 4)?)? as usize;
        let kind = slice(bytes, offset + 4, 4)?;
        if !size.is_multiple_of(4) {
            return Err(malformed());
        }
        let data = slice(bytes, offset + 8, size)?;
        if offset == 12 && kind != b"JSON" {
            return Err(malformed());
        }
        match kind {
            b"JSON" if json.is_none() => json = Some(data),
            b"BIN\0" if bin.is_none() => bin = Some(data),
            b"JSON" | b"BIN\0" => return Err(malformed()),
            _ => {}
        }
        offset += 8 + size;
    }
    Ok((json.ok_or_else(malformed)?, bin))
}

fn node_transform(node: &Node) -> Result<Matrix4<f64>> {
    if let Some(values) = node.matrix {
        if node.translation.is_some() || node.rotation.is_some() || node.scale.is_some() {
            return Err(malformed());
        }
        let matrix = Matrix4::from_column_slice(&values);
        if values.iter().any(|v| !v.is_finite())
            || (matrix.row(3) - nalgebra::RowVector4::new(0.0, 0.0, 0.0, 1.0)).norm() > 1e-12
        {
            return Err(malformed());
        }
        return Ok(matrix);
    }
    let t = node.translation.unwrap_or([0.0; 3]);
    let r = node.rotation.unwrap_or([0.0, 0.0, 0.0, 1.0]);
    let s = node.scale.unwrap_or([1.0; 3]);
    if t.iter().chain(&r).chain(&s).any(|v| !v.is_finite()) {
        return Err(malformed());
    }
    let quaternion = Quaternion::new(r[3], r[0], r[1], r[2]);
    if (quaternion.norm() - 1.0).abs() > 1e-5 {
        return Err(malformed());
    }
    Ok(Matrix4::new_translation(&Vector3::from(t))
        * UnitQuaternion::new_normalize(quaternion).to_homogeneous()
        * Matrix4::new_nonuniform_scaling(&Vector3::from(s)))
}

struct AccessorReader<'a> {
    doc: &'a Document,
    buffers: &'a [Cow<'a, [u8]>],
    limit: usize,
}

impl AccessorReader<'_> {
    fn view(&self, index: usize) -> Result<(&[u8], &View)> {
        let view = self.doc.buffer_views.get(index).ok_or_else(malformed)?;
        let buffer = self.buffers.get(view.buffer).ok_or_else(malformed)?;
        let declared = self
            .doc
            .buffers
            .get(view.buffer)
            .ok_or_else(malformed)?
            .byte_length;
        Ok((
            slice(
                slice(buffer, 0, declared)?,
                view.byte_offset,
                view.byte_length,
            )?,
            view,
        ))
    }

    fn read(&self, index: usize, components: usize) -> Result<Vec<f64>> {
        let a = self.doc.accessors.get(index).ok_or_else(malformed)?;
        if a.count == 0 {
            return Err(malformed());
        }
        let size = component_size(a.component_type)?;
        let width = size * components;
        let values = product(a.count, components, self.limit / 8)?;
        let mut output = vec![0.0; values];
        if let Some(view_index) = a.buffer_view {
            let (bytes, view) = self.view(view_index)?;
            let stride = view.byte_stride.unwrap_or(width);
            if stride < width
                || stride % size != 0
                || view
                    .byte_stride
                    .is_some_and(|s| !(4..=252).contains(&s) || s % 4 != 0)
                || a.byte_offset % size != 0
                || view
                    .byte_offset
                    .checked_add(a.byte_offset)
                    .ok_or_else(malformed)?
                    % size
                    != 0
            {
                return Err(malformed());
            }
            let last = (a.count - 1)
                .checked_mul(stride)
                .and_then(|v| v.checked_add(a.byte_offset))
                .ok_or_else(malformed)?;
            slice(bytes, last, width)?;
            for i in 0..a.count {
                for c in 0..components {
                    output[i * components + c] = component(
                        slice(bytes, a.byte_offset + i * stride + c * size, size)?,
                        a.component_type,
                    )?;
                }
            }
        } else if a.byte_offset != 0 || a.sparse.is_none() {
            return Err(malformed());
        }
        if let Some(sparse) = &a.sparse {
            if sparse.count == 0
                || sparse.count > a.count
                || !matches!(sparse.indices.component_type, 5121 | 5123 | 5125)
            {
                return Err(malformed());
            }
            let (indices, iv) = self.view(sparse.indices.buffer_view)?;
            let (data, dv) = self.view(sparse.values.buffer_view)?;
            if iv.byte_stride.is_some() || dv.byte_stride.is_some() {
                return Err(malformed());
            }
            let isize = component_size(sparse.indices.component_type)?;
            if sparse.indices.byte_offset % isize != 0 || sparse.values.byte_offset % size != 0 {
                return Err(malformed());
            }
            let indices = slice(
                indices,
                sparse.indices.byte_offset,
                product(sparse.count, isize, self.limit)?,
            )?;
            let data = slice(
                data,
                sparse.values.byte_offset,
                product(sparse.count, width, self.limit)?,
            )?;
            let mut previous = None;
            for i in 0..sparse.count {
                let index =
                    component(&indices[i * isize..], sparse.indices.component_type)? as usize;
                if index >= a.count || previous.is_some_and(|p| index <= p) {
                    return Err(malformed());
                }
                previous = Some(index);
                for c in 0..components {
                    output[index * components + c] =
                        component(&data[i * width + c * size..], a.component_type)?;
                }
            }
        }
        Ok(output)
    }
}

fn component_size(kind: u32) -> Result<usize> {
    match kind {
        5121 => Ok(1),
        5123 => Ok(2),
        5125 | 5126 => Ok(4),
        _ => Err(Error::Unsupported("glTF numeric component type")),
    }
}

fn component(bytes: &[u8], kind: u32) -> Result<f64> {
    finite(match kind {
        5121 => *bytes.first().ok_or_else(malformed)? as f64,
        5123 => Endian::Little.u16(bytes)? as f64,
        5125 => Endian::Little.u32(bytes)? as f64,
        5126 => f32::from_bits(Endian::Little.u32(bytes)?) as f64,
        _ => return Err(malformed()),
    })
}

fn tag_base_color(tag: Option<CardiacSurfaceTag>) -> [f64; 4] {
    match tag {
        Some(CardiacSurfaceTag::Epi) => [0.80, 0.28, 0.28, 1.0],
        Some(CardiacSurfaceTag::LvEndo) => [0.22, 0.52, 0.85, 1.0],
        Some(CardiacSurfaceTag::Base) => [0.88, 0.78, 0.25, 1.0],
        Some(CardiacSurfaceTag::RvEndo) => [0.25, 0.72, 0.62, 1.0],
        Some(CardiacSurfaceTag::Scar) => [0.55, 0.55, 0.58, 1.0],
        Some(CardiacSurfaceTag::Aorta) => [0.88, 0.42, 0.18, 1.0],
        Some(CardiacSurfaceTag::La) => [0.65, 0.35, 0.78, 1.0],
        Some(CardiacSurfaceTag::Ra) => [0.35, 0.68, 0.85, 1.0],
        Some(CardiacSurfaceTag::MitralRing) => [0.92, 0.62, 0.72, 1.0],
        Some(CardiacSurfaceTag::AorticRing) => [0.95, 0.72, 0.35, 1.0],
        None => [0.50, 0.50, 0.50, 1.0],
    }
}

/// Export a [`TaggedTriangleMesh`] from canonical Z-up metres to a 4-byte-aligned
/// binary `.glb` (glTF 2.0 Y-up metres) with one primitive + standardized material per tag.
pub fn export_tagged_glb(
    mesh: &TaggedTriangleMesh,
    model_id: Option<&str>,
    extras: Option<Value>,
) -> Result<Vec<u8>> {
    if mesh.triangles().is_empty() {
        return Err(Error::InvalidInput("cannot export empty mesh to glb"));
    }

    let limit = Limits::default().decoded_bytes;

    // Compact referenced vertices and transform canonical Z-up -> glTF Y-up
    let mut remap: HashMap<u32, u32> = HashMap::new();
    let mut compacted_vertices: Vec<[f32; 3]> = Vec::new();
    let mut min_pos = [f32::INFINITY; 3];
    let mut max_pos = [f32::NEG_INFINITY; 3];

    type TagGroup = (Option<CardiacSurfaceTag>, Vec<[u32; 3]>);
    let mut groups: BTreeMap<Option<u8>, TagGroup> = BTreeMap::new();

    for (&tri, &tag) in mesh.triangles().iter().zip(mesh.face_tags().iter()) {
        let mut mapped_tri = [0u32; 3];
        for (slot, old) in tri.into_iter().enumerate() {
            if let Some(&new_id) = remap.get(&old) {
                mapped_tri[slot] = new_id;
            } else {
                let p = *mesh
                    .vertices()
                    .get(old as usize)
                    .ok_or(Error::InvalidInput("triangle vertex index out of bounds"))?;
                if p.iter().any(|v| !v.is_finite()) {
                    return Err(Error::InvalidInput("mesh coordinates must be finite"));
                }
                let gltf_p = canonical_to_gltf_y_up(p);
                let coords = [gltf_p.x as f32, gltf_p.y as f32, gltf_p.z as f32];
                if coords.iter().any(|v| !v.is_finite()) {
                    return Err(Error::InvalidInput("coordinates exceed float32 range"));
                }
                for k in 0..3 {
                    min_pos[k] = min_pos[k].min(coords[k]);
                    max_pos[k] = max_pos[k].max(coords[k]);
                }
                let id = u32::try_from(compacted_vertices.len())
                    .map_err(|_| Error::ResourceLimit("vertex index exceeds u32"))?;
                compacted_vertices.push(coords);
                remap.insert(old, id);
                mapped_tri[slot] = id;
            }
        }
        let group_key = tag.map(|t| {
            CardiacSurfaceTag::ALL_TAGS
                .iter()
                .position(|&x| x == t)
                .unwrap_or(0) as u8
        });
        groups
            .entry(group_key)
            .or_insert_with(|| (tag, Vec::new()))
            .1
            .push(mapped_tri);
    }

    // Order: tagged groups first in ALL_TAGS order, then untagged (None)
    let mut ordered_groups: Vec<TagGroup> = Vec::new();
    let mut untagged_group = None;
    for (k, group) in groups {
        if k.is_some() {
            ordered_groups.push(group);
        } else {
            untagged_group = Some(group);
        }
    }
    if let Some(group) = untagged_group {
        ordered_groups.push(group);
    }

    let mut bin: Vec<u8> = Vec::new();
    let mut buffer_views: Vec<Value> = Vec::new();
    let mut accessors: Vec<Value> = Vec::new();
    let mut materials: Vec<Value> = Vec::new();
    let mut primitives: Vec<Value> = Vec::new();

    // Write POSITION buffer
    let pos_byte_len = compacted_vertices
        .len()
        .checked_mul(12)
        .ok_or(Error::ResourceLimit("glb binary size"))?;
    if pos_byte_len > limit {
        return Err(Error::ResourceLimit("glb binary size"));
    }
    for [x, y, z] in &compacted_vertices {
        bin.extend_from_slice(&x.to_le_bytes());
        bin.extend_from_slice(&y.to_le_bytes());
        bin.extend_from_slice(&z.to_le_bytes());
    }
    buffer_views.push(json!({
        "buffer": 0,
        "byteOffset": 0,
        "byteLength": pos_byte_len,
        "target": 34962
    }));
    accessors.push(json!({
        "bufferView": 0,
        "componentType": 5126,
        "count": compacted_vertices.len(),
        "type": "VEC3",
        "min": min_pos,
        "max": max_pos
    }));

    for (tag, tris) in ordered_groups {
        let mat_name = tag.map_or("untagged", CardiacSurfaceTag::as_str);
        let mat_idx = materials.len();
        materials.push(json!({
            "name": mat_name,
            "pbrMetallicRoughness": {
                "baseColorFactor": tag_base_color(tag),
                "metallicFactor": 0.0,
                "roughnessFactor": 0.7
            },
            "doubleSided": false
        }));

        let idx_offset = bin.len();
        let idx_byte_len = tris
            .len()
            .checked_mul(12)
            .ok_or(Error::ResourceLimit("glb binary size"))?;
        if bin.len().saturating_add(idx_byte_len) > limit {
            return Err(Error::ResourceLimit("glb binary size"));
        }
        for [a, b, c] in tris {
            bin.extend_from_slice(&a.to_le_bytes());
            bin.extend_from_slice(&b.to_le_bytes());
            bin.extend_from_slice(&c.to_le_bytes());
        }
        let view_idx = buffer_views.len();
        buffer_views.push(json!({
            "buffer": 0,
            "byteOffset": idx_offset,
            "byteLength": idx_byte_len,
            "target": 34963
        }));
        let acc_idx = accessors.len();
        accessors.push(json!({
            "bufferView": view_idx,
            "componentType": 5125,
            "count": idx_byte_len / 4,
            "type": "SCALAR"
        }));
        primitives.push(json!({
            "attributes": { "POSITION": 0 },
            "indices": acc_idx,
            "material": mat_idx,
            "mode": 4
        }));
    }

    while !bin.len().is_multiple_of(4) {
        bin.push(0);
    }

    let mut extras_map = Map::new();
    if let Some(extra_val) = extras {
        match extra_val {
            Value::Object(map) => {
                extras_map.extend(map);
            }
            other => {
                extras_map.insert("metadata".to_string(), other);
            }
        }
    }
    extras_map.insert("research_only".to_string(), Value::Bool(true));
    extras_map.insert("clinical_validation".to_string(), Value::Bool(false));
    extras_map.insert(
        "coordinate_frame".to_string(),
        Value::String("glTF 2.0 Y-up metres".to_string()),
    );
    if let Some(id) = model_id {
        extras_map.insert("model_id".to_string(), Value::String(id.to_string()));
    }

    let document = json!({
        "asset": { "version": "2.0", "generator": "hemo-io" },
        "scene": 0,
        "scenes": [{ "nodes": [0] }],
        "nodes": [{ "name": "heart_model", "mesh": 0 }],
        "meshes": [{ "name": "heart_model", "primitives": primitives }],
        "materials": materials,
        "buffers": [{ "byteLength": bin.len() }],
        "bufferViews": buffer_views,
        "accessors": accessors,
        "extras": Value::Object(extras_map)
    });

    let mut json_bytes = serde_json::to_vec(&document)
        .map_err(|_| Error::InvalidInput("failed to serialize glb json"))?;
    while !json_bytes.len().is_multiple_of(4) {
        json_bytes.push(b' ');
    }

    let total_len = 12usize
        .checked_add(8)
        .and_then(|n| n.checked_add(json_bytes.len()))
        .and_then(|n| n.checked_add(8))
        .and_then(|n| n.checked_add(bin.len()))
        .ok_or(Error::ResourceLimit("glb total size"))?;
    if total_len > limit || total_len > u32::MAX as usize {
        return Err(Error::ResourceLimit("glb total size"));
    }

    let mut out = Vec::with_capacity(total_len);
    out.extend_from_slice(b"glTF");
    out.extend_from_slice(&2u32.to_le_bytes());
    out.extend_from_slice(&(total_len as u32).to_le_bytes());

    out.extend_from_slice(&(json_bytes.len() as u32).to_le_bytes());
    out.extend_from_slice(b"JSON");
    out.extend_from_slice(&json_bytes);

    out.extend_from_slice(&(bin.len() as u32).to_le_bytes());
    out.extend_from_slice(b"BIN\0");
    out.extend_from_slice(&bin);

    Ok(out)
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_geom::heart::{ValidationStatus, validate_heart_model};

    fn make_tagged_tetra_prism() -> TaggedTriangleMesh {
        // Simple closed triangular prism in canonical Z-up metres (~0.08 m tall)
        let vertices = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.06, 0.0, 0.0),
            Point3::new(0.0, 0.06, 0.0),
            Point3::new(0.0, 0.0, 0.08),
            Point3::new(0.06, 0.0, 0.08),
            Point3::new(0.0, 0.06, 0.08),
        ];
        let triangles = vec![
            [0, 2, 1], // bottom (-Z) -> lv_endo
            [3, 4, 5], // top (+Z) -> base
            [0, 1, 4],
            [0, 4, 3], // side 1 -> epi
            [1, 2, 5],
            [1, 5, 4], // side 2 -> epi
            [2, 0, 3],
            [2, 3, 5], // side 3 -> epi
        ];
        let tags = vec![
            Some(CardiacSurfaceTag::LvEndo),
            Some(CardiacSurfaceTag::Base),
            Some(CardiacSurfaceTag::Epi),
            Some(CardiacSurfaceTag::Epi),
            Some(CardiacSurfaceTag::Epi),
            Some(CardiacSurfaceTag::Epi),
            Some(CardiacSurfaceTag::Epi),
            Some(CardiacSurfaceTag::Epi),
        ];
        TaggedTriangleMesh::from_raw_parts(vertices, triangles, tags).unwrap()
    }

    #[test]
    fn y_up_canonical_round_trip_is_exact_and_preserves_orientation() {
        let p = Point3::new(0.03, -0.04, 0.07);
        let q = gltf_y_up_to_canonical(canonical_to_gltf_y_up(p));
        assert!((p - q).norm() < 1e-15);

        let mesh = make_tagged_tetra_prism();
        let hash = mesh.canonical_model_hash();
        let glb = export_tagged_glb(&mesh, Some(&hash), Some(json!({ "source": "unit_test" })))
            .expect("export glb");

        // Verify with independent `gltf` crate in dev-dependencies
        let parsed = gltf::Gltf::from_slice(&glb).expect("independent gltf crate parse");
        assert_eq!(parsed.materials().count(), 3);
        let doc_json = parsed.document.as_json();
        let extras = doc_json.extras.as_ref().expect("extras present");
        let extras_val: Value = serde_json::from_str(extras.get()).expect("extras json");
        assert_eq!(extras_val["research_only"], true);
        assert_eq!(extras_val["clinical_validation"], false);
        assert_eq!(extras_val["coordinate_frame"], "glTF 2.0 Y-up metres");
        assert_eq!(extras_val["model_id"], hash);
        assert_eq!(extras_val["source"], "unit_test");

        // Re-import with our pure-Rust importer
        let reimported = import_tagged_glb(&glb, &Limits::default()).expect("reimport glb");
        assert_eq!(reimported.triangles().len(), mesh.triangles().len());
        assert_eq!(reimported.vertices().len(), mesh.vertices().len());

        // Check coordinates match within f32 precision and winding/volume matches
        let orig_report = validate_heart_model(&mesh);
        let re_report = validate_heart_model(&reimported);
        assert_eq!(
            re_report.topology.watertight,
            orig_report.topology.watertight
        );
        assert_eq!(re_report.topology.manifold, orig_report.topology.manifold);
        assert_eq!(
            re_report.topology.outward_normals,
            orig_report.topology.outward_normals
        );
        assert!(
            (re_report.topology.signed_volume_m3 - orig_report.topology.signed_volume_m3).abs()
                < 1e-8
        );
        assert_eq!(re_report.tags.regions.len(), 3);
    }

    #[test]
    fn imports_embedded_gltf_with_node_transforms_and_name_fallback() {
        // Box triangle in glTF Y-up with node rotation + material/node/mesh tag priority
        let mut bin = Vec::new();
        let coords: [[f32; 3]; 3] = [[0.0, 0.0, 0.0], [0.05, 0.0, 0.0], [0.0, 0.05, 0.0]];
        for c in coords {
            for f in c {
                bin.extend_from_slice(&f.to_le_bytes());
            }
        }
        let b64 = base64::Engine::encode(&base64::engine::general_purpose::STANDARD, &bin);
        let gltf_json = json!({
            "asset": { "version": "2.0" },
            "scene": 0,
            "scenes": [{ "nodes": [0] }],
            "nodes": [{
                "name": "LV-Endo.001",
                "mesh": 0,
                "translation": [0.0, 0.01, 0.0]
            }],
            "meshes": [{
                "name": "base",
                "primitives": [
                    {
                        "attributes": { "POSITION": 0 },
                        "material": 0
                    },
                    {
                        "attributes": { "POSITION": 0 },
                        "material": 1
                    }
                ]
            }],
            "materials": [
                { "name": "Epi.002" },
                { "name": "Material.001" }
            ],
            "buffers": [{
                "byteLength": bin.len(),
                "uri": format!("data:application/octet-stream;base64,{b64}")
            }],
            "bufferViews": [{
                "buffer": 0,
                "byteOffset": 0,
                "byteLength": bin.len()
            }],
            "accessors": [{
                "bufferView": 0,
                "componentType": 5126,
                "count": 3,
                "type": "VEC3"
            }]
        });
        let bytes = serde_json::to_vec(&gltf_json).unwrap();
        let mesh = import_tagged_glb(&bytes, &Limits::default()).expect("import embedded gltf");
        assert_eq!(mesh.triangles().len(), 2);
        // Primitive 0 uses material "Epi.002" -> Epi; Primitive 1 material is unrecognized so falls back to node "LV-Endo.001" -> LvEndo
        assert_eq!(
            mesh.face_tags(),
            &[
                Some(CardiacSurfaceTag::Epi),
                Some(CardiacSurfaceTag::LvEndo)
            ]
        );
        // Coincident vertices across the two primitives are welded
        assert_eq!(mesh.vertices().len(), 3);
        // glTF translation (0, 0.01, 0) -> canonical Z-up (0, 0, 0.01)
        assert!((mesh.vertices()[0] - Point3::new(0.0, 0.0, 0.01)).norm() < 1e-7);
    }

    #[test]
    fn rejects_external_buffer_uri_and_untagged_round_trip_uses_untagged_material() {
        let bad_gltf = json!({
            "asset": { "version": "2.0" },
            "buffers": [{ "byteLength": 12, "uri": "secret.bin" }]
        });
        let err = import_tagged_glb(&serde_json::to_vec(&bad_gltf).unwrap(), &Limits::default())
            .expect_err("external uri must be rejected");
        assert!(matches!(err, Error::Unsupported(_)));

        let untagged = TaggedTriangleMesh::from_raw_parts(
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.05, 0.0, 0.0),
                Point3::new(0.0, 0.05, 0.0),
            ],
            vec![[0, 1, 2]],
            vec![None],
        )
        .unwrap();
        let glb = export_tagged_glb(&untagged, None, None).unwrap();
        let _parsed = gltf::Gltf::from_slice(&glb).unwrap();
        let (json_chunk, _) = glb_chunks(&glb).unwrap();
        let doc_val: Value = serde_json::from_slice(json_chunk).unwrap();
        assert_eq!(doc_val["materials"][0]["name"], "untagged");
        let reimported = import_tagged_glb(&glb, &Limits::default()).unwrap();
        assert_eq!(reimported.face_tags(), &[None]);
        let report = validate_heart_model(&reimported);
        assert_eq!(report.status, ValidationStatus::NeedsRepair);
    }
}
