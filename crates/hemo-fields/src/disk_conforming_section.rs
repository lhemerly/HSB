//! Connect a complete disk-contained source section to a conforming cut.
//!
//! Selection is geometric, not anatomical, and does not establish physical
//! units, source mesh nonintersection, or the suitability of a boundary.
use hemo_core::{Error, Result};
use hemo_geom::{
    tetra_conforming_cut::{SelectedCut, SelectedCutLimits, SelectedCutPlane, cut_selected},
    tetra_plane_split::SplitOptions,
    volume::TetrahedralMesh,
};

use crate::{
    interior_section::{InteriorSection, SectionLimits},
    section_selection::{DiskSelectionLimits, select_disk_cells},
};

#[derive(Debug, Clone, Copy, Default)]
pub struct Limits {
    pub selection: DiskSelectionLimits,
    pub section: SectionLimits,
    pub cut: SelectedCutLimits,
}

/// Two independent geometric representations of the same source cell set.
/// The caller can observe supplied SI fields on the source section and, using
/// the cut's provenance, transfer them to the resulting domains.
#[derive(Debug)]
pub struct DiskConformingSection<'a> {
    section: InteriorSection<'a>,
    cut: SelectedCut<'a>,
}

impl<'a> DiskConformingSection<'a> {
    pub fn section(&self) -> &InteriorSection<'a> {
        &self.section
    }
    pub fn cut(&self) -> &SelectedCut<'a> {
        &self.cut
    }
}

/// Scan all cells for polygons entirely within the supplied disk; reject an
/// empty selection, ambiguous plane/rim geometry, and any disk containing
/// multiple disconnected section components. The first selected cell is used
/// as a deterministic seed; every cut-selected cell must exactly match the
/// disk selection before the result is returned. The shared plane tolerance
/// is `options.plane_tolerance_m`. Scanning, admission and the cut have their
/// own resource limits. Like the cut, its face sort is not interruptible.
pub fn build<'a>(
    mesh: &'a TetrahedralMesh,
    plane: SelectedCutPlane,
    options: SplitOptions,
    limits: Limits,
    cancelled: impl Fn() -> bool,
) -> Result<DiskConformingSection<'a>> {
    let cells = select_disk_cells(
        mesh,
        plane.origin_m,
        plane.normal,
        plane.disk_radius_m,
        options.plane_tolerance_m,
        limits.selection,
        &cancelled,
    )?;
    let seed = *cells
        .first()
        .ok_or(Error::InvalidInput("empty disk section"))?;
    let section = InteriorSection::new(
        mesh,
        &cells,
        plane.origin_m,
        plane.normal,
        options.plane_tolerance_m,
        limits.section,
        &cancelled,
    )?;
    let cut = cut_selected(mesh, plane, seed, options, limits.cut, &cancelled)?;
    if cut.selected_cells() != cells {
        return Err(Error::InvalidInput("disk section is not one connected cut"));
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(DiskConformingSection { section, cut })
}
