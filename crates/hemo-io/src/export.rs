//! Visualization payloads preserve vertex ordering and publish only explicitly
//! requested physical arrays. They are live-session exports, separate from the
//! more restrictive de-identified scientific dataset schema.
use base64::Engine;
use hemo_core::{Error, Result};
use hemo_geom::TriangleMesh;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::io::Write;

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
#[serde(rename_all = "lowercase")]
pub enum ExportFormat {
    Gltf,
    Glb,
    Vtp,
}
#[derive(Debug, Clone, Copy)]
pub enum Compression {
    None,
    Gzip,
}
pub struct ExportOptions {
    pub format: ExportFormat,
    pub compression: Compression,
    pub maximum_bytes: usize,
}
pub struct ExportPayload {
    pub media_type: &'static str,
    pub content_encoding: Option<&'static str>,
    pub bytes: Vec<u8>,
}

#[derive(Default)]
pub struct VertexFields<'a> {
    pub pressure_pa: Option<&'a [f32]>,
    pub velocity_m_s: Option<&'a [[f32; 3]]>,
    pub wss_pa: Option<&'a [[f32; 3]]>,
    pub tawss_pa: Option<&'a [f32]>,
    pub osi: Option<&'a [f32]>,
}
impl VertexFields<'_> {
    fn arrays(&self) -> Vec<(&'static str, &'static str, usize, &[f32])> {
        let mut result = Vec::new();
        if let Some(v) = self.pressure_pa {
            result.push(("pressure_pa", "_PRESSURE_PA", 1, v));
        }
        if let Some(v) = self.velocity_m_s {
            result.push(("velocity_m_s", "_VELOCITY_M_S", 3, v.as_flattened()));
        }
        if let Some(v) = self.wss_pa {
            result.push(("wss_pa", "_WSS_PA", 3, v.as_flattened()));
        }
        if let Some(v) = self.tawss_pa {
            result.push(("tawss_pa", "_TAWSS_PA", 1, v));
        }
        if let Some(v) = self.osi {
            result.push(("osi", "_OSI", 1, v));
        }
        result
    }
    fn validate(&self, count: usize) -> Result<()> {
        for (_, _, components, values) in self.arrays() {
            if values.len() != count * components || values.iter().any(|v| !v.is_finite()) {
                return Err(Error::InvalidInput(
                    "visualization fields must match vertex count and be finite",
                ));
            }
        }
        if self
            .osi
            .is_some_and(|v| v.iter().any(|x| !(0.0..=0.5).contains(x)))
            || self.tawss_pa.is_some_and(|v| v.iter().any(|&x| x < 0.0))
        {
            return Err(Error::InvalidInput("invalid shear biomarker field"));
        }
        Ok(())
    }
}

pub trait VisualizationExporter: Send + Sync {
    fn export(
        &self,
        mesh: &TriangleMesh,
        fields: &VertexFields<'_>,
        options: ExportOptions,
    ) -> Result<ExportPayload>;
}
pub struct BufferVisualizationExporter;
impl VisualizationExporter for BufferVisualizationExporter {
    fn export(
        &self,
        mesh: &TriangleMesh,
        fields: &VertexFields<'_>,
        options: ExportOptions,
    ) -> Result<ExportPayload> {
        fields.validate(mesh.vertices().len())?;
        let (media_type, bytes) = match options.format {
            ExportFormat::Gltf => (
                "model/gltf+json",
                gltf(mesh, fields, false, options.maximum_bytes)?,
            ),
            ExportFormat::Glb => (
                "model/gltf-binary",
                gltf(mesh, fields, true, options.maximum_bytes)?,
            ),
            ExportFormat::Vtp => (
                "application/vnd.vtk.vtp",
                vtp(mesh, fields, options.maximum_bytes)?,
            ),
        };
        let (content_encoding, bytes) = match options.compression {
            Compression::None => (None, bytes),
            Compression::Gzip => {
                let mut encoder = flate2::write::GzEncoder::new(
                    LimitedWriter::new(options.maximum_bytes),
                    flate2::Compression::default(),
                );
                encoder.write_all(&bytes).map_err(|_| limit_error())?;
                (
                    Some("gzip"),
                    encoder.finish().map_err(|_| limit_error())?.bytes,
                )
            }
        };
        Ok(ExportPayload {
            media_type,
            content_encoding,
            bytes,
        })
    }
}

struct LimitedWriter {
    bytes: Vec<u8>,
    limit: usize,
}
impl LimitedWriter {
    fn new(limit: usize) -> Self {
        Self {
            bytes: Vec::new(),
            limit,
        }
    }
}
impl Write for LimitedWriter {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if bytes.len() > self.limit.saturating_sub(self.bytes.len()) {
            return Err(std::io::Error::other("output limit"));
        }
        self.bytes.extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
fn limit_error() -> Error {
    Error::ResourceLimit("visualization output size")
}

struct GltfWriter {
    binary: LimitedWriter,
    views: Vec<Value>,
    accessors: Vec<Value>,
}
impl GltfWriter {
    fn floats(
        &mut self,
        count: usize,
        components: usize,
        values: impl Iterator<Item = f32>,
        bounds: bool,
    ) -> Result<usize> {
        let offset = self.binary.bytes.len();
        let mut min = vec![f32::INFINITY; components];
        let mut max = vec![f32::NEG_INFINITY; components];
        let mut seen = 0;
        for (i, value) in values.enumerate() {
            if !value.is_finite() {
                return Err(Error::InvalidInput(
                    "visualization coordinates exceed float32 range",
                ));
            }
            self.binary
                .write_all(&value.to_le_bytes())
                .map_err(|_| limit_error())?;
            min[i % components] = min[i % components].min(value);
            max[i % components] = max[i % components].max(value);
            seen += 1;
        }
        if seen != count * components {
            return Err(Error::InvalidInput("visualization array size"));
        }
        self.views
            .push(json!({"buffer":0,"byteOffset":offset,"byteLength":seen*4,"target":34962}));
        let mut accessor = json!({"bufferView":self.views.len()-1,"componentType":5126,"count":count,"type":if components==1 {"SCALAR"} else {"VEC3"}});
        if bounds {
            accessor["min"] = json!(min);
            accessor["max"] = json!(max);
        }
        self.accessors.push(accessor);
        Ok(self.accessors.len() - 1)
    }
}
fn gltf(
    mesh: &TriangleMesh,
    fields: &VertexFields<'_>,
    binary: bool,
    limit: usize,
) -> Result<Vec<u8>> {
    let mut writer = GltfWriter {
        binary: LimitedWriter::new(limit),
        views: Vec::new(),
        accessors: Vec::new(),
    };
    let position = writer.floats(
        mesh.vertices().len(),
        3,
        mesh.vertices()
            .iter()
            .flat_map(|p| [p.x as f32, p.y as f32, p.z as f32]),
        true,
    )?;
    let mut attributes = json!({"POSITION":position});
    for (_, name, components, values) in fields.arrays() {
        attributes[name] = json!(writer.floats(
            mesh.vertices().len(),
            components,
            values.iter().copied(),
            false
        )?);
    }
    let index_offset = writer.binary.bytes.len();
    for face in mesh.triangles() {
        for index in face {
            writer
                .binary
                .write_all(&index.to_le_bytes())
                .map_err(|_| limit_error())?;
        }
    }
    writer.views.push(json!({"buffer":0,"byteOffset":index_offset,"byteLength":mesh.triangles().len()*12,"target":34963}));
    writer.accessors.push(json!({"bufferView":writer.views.len()-1,"componentType":5125,"count":mesh.triangles().len()*3,"type":"SCALAR"}));
    let mut document = json!({
        "asset":{"version":"2.0","generator":"hemo-io"},"scene":0,"scenes":[{"nodes":[0]}],"nodes":[{"mesh":0}],
        "meshes":[{"primitives":[{"attributes":attributes,"indices":writer.accessors.len()-1,"mode":4}]}],
        "buffers":[{"byteLength":writer.binary.bytes.len()}],"bufferViews":writer.views,"accessors":writer.accessors,
        "extras":{"hemo_units":{"POSITION":"m","_PRESSURE_PA":"Pa","_VELOCITY_M_S":"m/s","_WSS_PA":"Pa","_TAWSS_PA":"Pa","_OSI":"dimensionless"}}
    });
    if !binary {
        if writer.binary.bytes.len().div_ceil(3).saturating_mul(4) > limit {
            return Err(limit_error());
        }
        document["buffers"][0]["uri"] = json!(format!(
            "data:application/octet-stream;base64,{}",
            base64::engine::general_purpose::STANDARD.encode(&writer.binary.bytes)
        ));
    }
    let mut json_writer = LimitedWriter::new(limit);
    serde_json::to_writer(&mut json_writer, &document).map_err(|_| limit_error())?;
    if !binary {
        return Ok(json_writer.bytes);
    }
    while !json_writer.bytes.len().is_multiple_of(4) {
        json_writer.write_all(b" ").map_err(|_| limit_error())?;
    }
    let total = 20usize
        .checked_add(json_writer.bytes.len())
        .and_then(|n| n.checked_add(8))
        .and_then(|n| n.checked_add(writer.binary.bytes.len()))
        .ok_or_else(limit_error)?;
    if total > limit || total > u32::MAX as usize {
        return Err(limit_error());
    }
    let mut result = LimitedWriter::new(limit);
    result.write_all(b"glTF").map_err(|_| limit_error())?;
    for n in [2, total as u32, json_writer.bytes.len() as u32] {
        result
            .write_all(&n.to_le_bytes())
            .map_err(|_| limit_error())?;
    }
    result.write_all(b"JSON").map_err(|_| limit_error())?;
    result
        .write_all(&json_writer.bytes)
        .map_err(|_| limit_error())?;
    result
        .write_all(&(writer.binary.bytes.len() as u32).to_le_bytes())
        .map_err(|_| limit_error())?;
    result.write_all(b"BIN\0").map_err(|_| limit_error())?;
    result
        .write_all(&writer.binary.bytes)
        .map_err(|_| limit_error())?;
    Ok(result.bytes)
}

fn vtp(mesh: &TriangleMesh, fields: &VertexFields<'_>, limit: usize) -> Result<Vec<u8>> {
    let mut out = LimitedWriter::new(limit);
    let mut appended = LimitedWriter::new(limit);
    write!(out,"<?xml version=\"1.0\"?><VTKFile type=\"PolyData\" version=\"1.0\" byte_order=\"LittleEndian\" header_type=\"UInt64\" compressor=\"vtkZLibDataCompressor\"><PolyData><Piece NumberOfPoints=\"{}\" NumberOfPolys=\"{}\" NumberOfVerts=\"0\" NumberOfLines=\"0\" NumberOfStrips=\"0\"><Points>",mesh.vertices().len(),mesh.triangles().len()).map_err(|_|limit_error())?;
    let mut raw = LimitedWriter::new(limit);
    for p in mesh.vertices() {
        for value in [p.x, p.y, p.z] {
            raw.write_all(&value.to_le_bytes())
                .map_err(|_| limit_error())?;
        }
    }
    vtp_array(
        &mut out,
        &mut appended,
        "Points",
        "Float64",
        3,
        &raw.bytes,
        limit,
    )?;
    out.write_all(b"</Points><Polys>")
        .map_err(|_| limit_error())?;
    raw.bytes.clear();
    for face in mesh.triangles() {
        for value in face {
            raw.write_all(&value.to_le_bytes())
                .map_err(|_| limit_error())?;
        }
    }
    vtp_array(
        &mut out,
        &mut appended,
        "connectivity",
        "UInt32",
        1,
        &raw.bytes,
        limit,
    )?;
    raw.bytes.clear();
    for i in 1..=mesh.triangles().len() {
        raw.write_all(&((i * 3) as u64).to_le_bytes())
            .map_err(|_| limit_error())?;
    }
    vtp_array(
        &mut out,
        &mut appended,
        "offsets",
        "UInt64",
        1,
        &raw.bytes,
        limit,
    )?;
    out.write_all(b"</Polys><PointData>")
        .map_err(|_| limit_error())?;
    for (name, _, components, values) in fields.arrays() {
        raw.bytes.clear();
        for value in values {
            raw.write_all(&value.to_le_bytes())
                .map_err(|_| limit_error())?;
        }
        vtp_array(
            &mut out,
            &mut appended,
            name,
            "Float32",
            components,
            &raw.bytes,
            limit,
        )?;
    }
    out.write_all(b"</PointData></Piece></PolyData><AppendedData encoding=\"base64\">_")
        .map_err(|_| limit_error())?;
    out.write_all(&appended.bytes).map_err(|_| limit_error())?;
    out.write_all(b"</AppendedData></VTKFile>")
        .map_err(|_| limit_error())?;
    Ok(out.bytes)
}
fn vtp_array(
    out: &mut LimitedWriter,
    appended: &mut LimitedWriter,
    name: &str,
    kind: &str,
    components: usize,
    bytes: &[u8],
    limit: usize,
) -> Result<()> {
    let block_size = 32768;
    let blocks = bytes.len().div_ceil(block_size);
    let mut encoded = LimitedWriter::new(limit);
    for value in [
        blocks as u64,
        block_size as u64,
        (bytes.len() % block_size) as u64,
    ] {
        encoded
            .write_all(&value.to_le_bytes())
            .map_err(|_| limit_error())?;
    }
    let mut compressed = Vec::new();
    for block in bytes.chunks(block_size) {
        let mut encoder = flate2::write::ZlibEncoder::new(
            LimitedWriter::new(limit),
            flate2::Compression::default(),
        );
        encoder.write_all(block).map_err(|_| limit_error())?;
        let block = encoder.finish().map_err(|_| limit_error())?.bytes;
        encoded
            .write_all(&(block.len() as u64).to_le_bytes())
            .map_err(|_| limit_error())?;
        compressed.push(block);
    }
    write!(out,"<DataArray type=\"{kind}\" Name=\"{name}\" NumberOfComponents=\"{components}\" format=\"appended\" offset=\"{}\"/>",appended.bytes.len()).map_err(|_|limit_error())?;
    let header = base64::engine::general_purpose::STANDARD.encode(&encoded.bytes);
    appended
        .write_all(header.as_bytes())
        .map_err(|_| limit_error())?;
    encoded.bytes.clear();
    for block in compressed {
        encoded.write_all(&block).map_err(|_| limit_error())?;
    }
    let data = base64::engine::general_purpose::STANDARD.encode(&encoded.bytes);
    appended
        .write_all(data.as_bytes())
        .map_err(|_| limit_error())?;
    Ok(())
}
