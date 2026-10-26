use crate::{
    mesh::{MeshBuilder, MeshFormat},
    util::{Endian, base64_decode, finite, malformed, product, slice},
};
use hemo_core::{Error, Result};
use hemo_geom::Point3;
use nalgebra::{Matrix4, Quaternion, UnitQuaternion, Vector3};
use serde::Deserialize;
use std::{borrow::Cow, collections::BTreeMap};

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
struct Node {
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
    primitives: Vec<Primitive>,
}
#[derive(Deserialize)]
struct Primitive {
    attributes: BTreeMap<String, usize>,
    indices: Option<usize>,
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

pub(crate) fn parse(bytes: &[u8], format: MeshFormat, output: &mut MeshBuilder) -> Result<()> {
    let (json, bin) = if format == MeshFormat::Glb {
        glb_chunks(bytes)?
    } else {
        (bytes, None)
    };
    let doc: Document = serde_json::from_slice(json).map_err(|_| malformed())?;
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
    if doc.nodes.len() > 100_000 || doc.meshes.len() > 100_000 || doc.accessors.len() > 100_000 {
        return Err(Error::ResourceLimit("glTF object count"));
    }
    let mut buffers = Vec::new();
    let mut decoded = 0usize;
    for (i, buffer) in doc.buffers.iter().enumerate() {
        let remaining = output.options.limits.decoded_bytes.saturating_sub(decoded);
        if buffer.byte_length > remaining {
            return Err(Error::ResourceLimit("glTF decoded buffers"));
        }
        let data = match &buffer.uri {
            None if i == 0 => Cow::Borrowed(bin.ok_or_else(malformed)?),
            Some(uri) => {
                let data = uri
                    .strip_prefix("data:application/octet-stream;base64,")
                    .or_else(|| uri.strip_prefix("data:application/gltf-buffer;base64,"))
                    .ok_or(Error::Unsupported(
                        "external or unsupported glTF buffer URI",
                    ))?;
                Cow::Owned(base64_decode(data.as_bytes(), remaining)?)
            }
            _ => return Err(malformed()),
        };
        if data.len() < buffer.byte_length || data.len() > buffer.byte_length + 3 {
            return Err(malformed());
        }
        decoded = decoded
            .checked_add(data.len())
            .ok_or(Error::ResourceLimit("glTF decoded buffers"))?;
        if decoded > output.options.limits.decoded_bytes {
            return Err(Error::ResourceLimit("glTF decoded buffers"));
        }
        buffers.push(data);
    }
    let reader = AccessorReader {
        doc: &doc,
        buffers: &buffers,
        limit: output.options.limits.decoded_bytes,
    };
    if doc.nodes.is_empty() && doc.scenes.is_empty() {
        for mesh in &doc.meshes {
            append_mesh(mesh, &reader, Matrix4::identity(), output)?;
        }
        return Ok(());
    }
    let scene = doc.scene.unwrap_or(0);
    if doc.scene.is_none() && doc.scenes.len() != 1 {
        return Err(Error::InvalidInput(
            "glTF needs an unambiguous default scene",
        ));
    }
    let scene = doc.scenes.get(scene).ok_or_else(malformed)?;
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
        let matrix = parent * transform(node)?;
        if matrix.iter().any(|v| !v.is_finite()) {
            return Err(malformed());
        }
        if let Some(mesh) = node.mesh {
            append_mesh(
                doc.meshes.get(mesh).ok_or_else(malformed)?,
                &reader,
                matrix,
                output,
            )?;
        }
        for &child in node.children.iter().rev() {
            stack.push((child, matrix, depth + 1));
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

fn transform(node: &Node) -> Result<Matrix4<f64>> {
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

fn append_mesh(
    mesh: &Mesh,
    reader: &AccessorReader<'_>,
    matrix: Matrix4<f64>,
    output: &mut MeshBuilder,
) -> Result<()> {
    let determinant = matrix.fixed_view::<3, 3>(0, 0).determinant();
    if !determinant.is_finite() || determinant == 0.0 {
        return Err(malformed());
    }
    for primitive in &mesh.primitives {
        if !primitive.targets.is_empty() {
            return Err(Error::Unsupported("glTF morph targets"));
        }
        let position = *primitive.attributes.get("POSITION").ok_or_else(malformed)?;
        let accessor = reader.doc.accessors.get(position).ok_or_else(malformed)?;
        if accessor.component_type != 5126 || accessor.kind != "VEC3" || accessor.normalized {
            return Err(Error::Unsupported("glTF position accessor"));
        }
        output.check_vertices(accessor.count)?;
        let positions = reader.read(position, 3)?;
        let base = output.vertices.len() as u32;
        for xyz in positions.as_chunks::<3>().0.iter() {
            output.vertex(matrix.transform_point(&Point3::new(xyz[0], xyz[1], xyz[2])))?;
        }
        let indices = if let Some(index) = primitive.indices {
            let a = reader.doc.accessors.get(index).ok_or_else(malformed)?;
            if a.kind != "SCALAR" || !matches!(a.component_type, 5121 | 5123 | 5125) || a.normalized
            {
                return Err(malformed());
            }
            if a.count > output.options.limits.triangles.saturating_mul(3) {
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
        let mut face = |mut f: [u32; 3]| {
            for index in &mut f {
                *index = index.checked_add(base).ok_or_else(malformed)?;
            }
            if determinant < 0.0 {
                f.swap(1, 2);
            }
            output.triangle(f)
        };
        match primitive.mode.unwrap_or(4) {
            4 if indices.len() % 3 == 0 => {
                for f in indices.as_chunks::<3>().0.iter() {
                    face([f[0], f[1], f[2]])?;
                }
            }
            5 if indices.len() >= 3 => {
                for (i, f) in indices.windows(3).enumerate() {
                    if f[0] != f[1] && f[1] != f[2] && f[0] != f[2] {
                        face(if i % 2 == 0 {
                            [f[0], f[1], f[2]]
                        } else {
                            [f[1], f[0], f[2]]
                        })?;
                    }
                }
            }
            6 if indices.len() >= 3 => {
                for f in indices[1..].windows(2) {
                    face([indices[0], f[0], f[1]])?;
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
