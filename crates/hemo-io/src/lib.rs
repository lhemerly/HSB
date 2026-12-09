//! Bounded clinical and geometry IO. The local DICOM workflow reads explicitly
//! selected files. Parsers never resolve URLs or retain arbitrary source
//! metadata. Every format uses bounded admission. Surface parsers produce SI
//! geometry; the VTU research reader retains declared source units until an
//! explicit SI conversion.
pub mod centerline;
pub mod clinical;
pub mod dicom_workflow;
pub mod export;
mod gltf;
pub mod heart_gltf;
mod mesh;
pub mod obj;
mod ply;
mod stl;
pub mod tetgen;
mod util;
mod vtk_xml;
mod vtp;
pub mod vtu;
pub mod vtu_heart;

use hemo_core::{Error, Result};
pub use mesh::{BufferMeshParser, GeometryUnits, MeshFormat, MeshParser, ParseOptions};

#[derive(Debug, Clone, Copy)]
pub struct Limits {
    pub input_bytes: usize,
    pub decoded_bytes: usize,
    pub vertices: usize,
    pub triangles: usize,
    pub voxels: usize,
    pub waveform_samples: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            input_bytes: 500_000_000,
            decoded_bytes: 500_000_000,
            vertices: 5_000_000,
            triangles: 10_000_000,
            voxels: 100_000_000,
            waveform_samples: 1_000_000,
        }
    }
}

impl Limits {
    pub fn check_input(&self, bytes: &[u8]) -> Result<()> {
        if bytes.is_empty() {
            return Err(Error::InvalidInput("empty input"));
        }
        if bytes.len() > self.input_bytes {
            return Err(Error::ResourceLimit("input bytes"));
        }
        Ok(())
    }
}

/// Bounded chunk accumulator for the transport layer. It rejects the chunk
/// that would exceed the configured limit before reserving or copying it.
/// Memory is wiped on drop; OS page locking is not provided by this type.
pub struct BoundedBuffer {
    bytes: zeroize::Zeroizing<Vec<u8>>,
    limit: usize,
}
impl BoundedBuffer {
    pub fn new(limit: usize) -> Self {
        Self {
            bytes: zeroize::Zeroizing::new(Vec::new()),
            limit,
        }
    }
    pub fn push(&mut self, chunk: &[u8]) -> Result<()> {
        let total = self
            .bytes
            .len()
            .checked_add(chunk.len())
            .ok_or(Error::ResourceLimit("input bytes"))?;
        if total > self.limit {
            return Err(Error::ResourceLimit("input bytes"));
        }
        self.bytes
            .try_reserve(chunk.len())
            .map_err(|_| Error::ResourceLimit("input allocation"))?;
        self.bytes.extend_from_slice(chunk);
        Ok(())
    }
    pub fn as_bytes(&self) -> &[u8] {
        &self.bytes
    }
    /// Transfer a bounded upload to a background owner without copying it.
    pub fn into_zeroizing(self) -> zeroize::Zeroizing<Vec<u8>> {
        self.bytes
    }
}
