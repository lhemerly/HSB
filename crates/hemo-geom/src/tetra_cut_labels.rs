//! Carry explicit wall/port labels through a selected conforming cut.
//!
//! Labels describe caller-supplied classifications; they do not establish
//! anatomy, physical boundary conditions, or the suitability of a cap as a port.
use std::collections::BTreeSet;

use hemo_core::{Error, Result};

use crate::{
    tetra_conforming_cut::{BoundarySource, SelectedCut},
    volume::TetrahedralMesh,
    voxel_links::FaceLabel,
};

#[derive(Debug, Clone, Copy)]
pub struct Limits {
    pub maximum_source_faces: usize,
    pub maximum_output_faces: usize,
    pub maximum_port_ids: usize,
}

/// Fresh port identities for the two oriented sides of the selected cap.
#[derive(Debug, Clone, Copy)]
pub struct CapPorts {
    pub positive: u32,
    pub negative: u32,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            maximum_source_faces: 1_000_000,
            maximum_output_faces: 2_000_000,
            maximum_port_ids: 100_000,
        }
    }
}

/// Labels are tied to the exact cut whose domain boundary order they follow.
#[derive(Debug)]
pub struct CutLabels<'c, 'm> {
    cut: &'c SelectedCut<'m>,
    labels: Vec<Vec<FaceLabel>>,
}

impl<'c, 'm> CutLabels<'c, 'm> {
    pub fn cut(&self) -> &'c SelectedCut<'m> {
        self.cut
    }

    /// One label for each boundary face of each corresponding cut domain.
    pub fn domains(&self) -> &[Vec<FaceLabel>] {
        &self.labels
    }
}

/// Transfer original boundary labels and assign distinct fresh port IDs to
/// the positive and negative sides of the cap. `source` must be the identical
/// mesh borrowed by the cut, and the original labels follow its boundary-face
/// order. Declared port IDs may be absent from a particular source mesh, but
/// every used port must be declared and both cap IDs must be new. Output is
/// returned only after every cap face has been assigned exactly once.
pub fn transfer<'c, 'm>(
    source: &TetrahedralMesh,
    cut: &'c SelectedCut<'m>,
    labels: &[FaceLabel],
    declared_ports: &[u32],
    cap_ports: CapPorts,
    limits: Limits,
    cancelled: impl Fn() -> bool,
) -> Result<CutLabels<'c, 'm>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if limits.maximum_source_faces == 0
        || limits.maximum_output_faces == 0
        || limits.maximum_port_ids == 0
    {
        return Err(Error::InvalidInput("cut label limits"));
    }
    if labels.len() != source.boundary_faces().len() {
        return Err(Error::InvalidInput("cut source label dimensions"));
    }
    if labels.len() > limits.maximum_source_faces || declared_ports.len() > limits.maximum_port_ids
    {
        return Err(Error::ResourceLimit("cut source labels"));
    }
    let declared: BTreeSet<_> = declared_ports.iter().copied().collect();
    if declared.len() != declared_ports.len()
        || cap_ports.positive == cap_ports.negative
        || declared.contains(&cap_ports.positive)
        || declared.contains(&cap_ports.negative)
    {
        return Err(Error::InvalidInput("cut port IDs"));
    }
    for (i, label) in labels.iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        match label {
            FaceLabel::Wall => {}
            FaceLabel::Port(id) if declared.contains(id) => {}
            _ => {
                return Err(Error::InvalidInput(
                    "unspecified or undeclared cut source label",
                ));
            }
        }
    }
    let mut total = 0usize;
    for domain in cut.domains() {
        if !std::ptr::eq(source, domain.source_mesh()) {
            return Err(Error::InvalidInput("cut label source identity"));
        }
        total = total
            .checked_add(domain.mesh().boundary_faces().len())
            .ok_or(Error::ResourceLimit("cut output labels"))?;
    }
    if total > limits.maximum_output_faces {
        return Err(Error::ResourceLimit("cut output labels"));
    }
    let mut output = Vec::with_capacity(cut.domains().len());
    for domain in cut.domains() {
        let mut out = Vec::with_capacity(domain.boundary_sources().len());
        for (i, origin) in domain.boundary_sources().iter().enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            out.push(match *origin {
                BoundarySource::OriginalFace(id) => *labels
                    .get(id as usize)
                    .ok_or(Error::InvalidInput("cut boundary provenance"))?,
                BoundarySource::CutCap => FaceLabel::Unspecified,
            });
        }
        output.push(out);
    }
    for (i, pair) in cut.cap_pairs().iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for (face, port) in [
            (pair.positive, cap_ports.positive),
            (pair.negative, cap_ports.negative),
        ] {
            let slot = output
                .get_mut(face.domain)
                .and_then(|d| d.get_mut(face.boundary_face as usize))
                .ok_or(Error::InvalidInput("cut cap reference"))?;
            if *slot != FaceLabel::Unspecified {
                return Err(Error::InvalidInput("duplicate or non-cap face"));
            }
            *slot = FaceLabel::Port(port);
        }
    }
    for domain in &output {
        for (i, label) in domain.iter().enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            if *label == FaceLabel::Unspecified {
                return Err(Error::InvalidInput("unpaired cut cap"));
            }
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(CutLabels {
        cut,
        labels: output,
    })
}
