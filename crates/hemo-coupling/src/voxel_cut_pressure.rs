//! Experimental bridge from an explicitly labeled cut domain to pressure nodes.
//!
//! This preserves the exact mesh/face-label association while sampling and
//! tracing links. It does not validate anatomical geometry, pressure-node
//! accuracy, physical boundary conditions, or a physiological flow solution.
use hemo_core::{Error, Result};
use hemo_geom::{
    tetra_cut_labels::CutLabels,
    voxel_links::{self, Classification, FaceLabel, FluidLinkMap, LinkMap},
    voxel_map::{Grid, VoxelMap},
    voxel_port_graph,
};
use hemo_solver_3d::Config;
use std::collections::BTreeSet;

use crate::voxel_pressure_map::{ClassifiedLinks, Mapping, MappingOptions, map_pressure_nodes};

#[derive(Clone, Copy)]
pub struct Options<'a> {
    pub voxel: hemo_geom::voxel_map::Options,
    pub boundary_links: voxel_links::Options,
    pub fluid_links: voxel_links::Options,
    pub pressure: MappingOptions<'a>,
}

/// Geometry, labels, classified links and mapping for one exact cut domain.
/// A missing `pressure_domain` in the mapping means coverage was insufficient.
#[derive(Debug)]
pub struct CutPressureMapping<'a> {
    domain_index: usize,
    labels: &'a [FaceLabel],
    voxel: VoxelMap<'a>,
    boundary: LinkMap,
    fluid: FluidLinkMap,
    mapping: Mapping,
    unresolved_boundary_links: usize,
    clear_fluid_components: usize,
}

impl<'a> CutPressureMapping<'a> {
    pub fn domain_index(&self) -> usize {
        self.domain_index
    }
    pub fn labels(&self) -> &'a [FaceLabel] {
        self.labels
    }
    pub fn voxel(&self) -> &VoxelMap<'a> {
        &self.voxel
    }
    pub fn boundary_links(&self) -> &LinkMap {
        &self.boundary
    }
    pub fn fluid_links(&self) -> &FluidLinkMap {
        &self.fluid
    }
    pub fn mapping(&self) -> &Mapping {
        &self.mapping
    }
    pub fn unresolved_boundary_links(&self) -> usize {
        self.unresolved_boundary_links
    }
    /// Connected components of the original fluid centers using only links
    /// classified clear, before pressure nodes are added.
    pub fn clear_fluid_components(&self) -> usize {
        self.clear_fluid_components
    }
}

/// Voxelize a labeled output domain, trace its source-boundary and fluid links,
/// and run the conservative pressure-node mapper. Grid dimensions and spacing
/// must exactly match the solver configuration. Declared port coverage is
/// evaluated by the existing mapper; incomplete coverage or any unresolved
/// boundary link, or disconnected clear-link fluid centers, withholds the
/// pressure domain. Every source-face port label must be declared, including
/// ports with no sampled links. All work is bounded by the supplied limits.
pub fn map<'a>(
    labels: &'a CutLabels<'_, '_>,
    domain_index: usize,
    grid: Grid,
    config: Config,
    options: Options<'_>,
    cancelled: impl Fn() -> bool,
) -> Result<CutPressureMapping<'a>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if grid.dimensions != config.dimensions || grid.spacing_m != config.spacing_m {
        return Err(Error::InvalidInput("cut voxel solver grid mismatch"));
    }
    let domain = labels
        .cut()
        .domains()
        .get(domain_index)
        .ok_or(Error::InvalidInput("cut voxel domain"))?;
    let faces = labels
        .domains()
        .get(domain_index)
        .ok_or(Error::InvalidInput("cut voxel labels"))?;
    if options.pressure.port_ids.len() > options.pressure.limits.maximum_links
        || options.pressure.port_ids.len() > 100_000
    {
        return Err(Error::ResourceLimit("cut voxel ports"));
    }
    let declared: BTreeSet<_> = options.pressure.port_ids.iter().copied().collect();
    if declared.is_empty() || declared.len() != options.pressure.port_ids.len() {
        return Err(Error::InvalidInput("cut voxel port declarations"));
    }
    for (i, label) in faces.iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        match label {
            FaceLabel::Wall => {}
            FaceLabel::Port(id) if declared.contains(id) => {}
            _ => {
                return Err(Error::InvalidInput(
                    "cut voxel undeclared or unspecified label",
                ));
            }
        }
    }
    let voxel = VoxelMap::build(domain.mesh(), grid, options.voxel, &cancelled)?;
    let boundary = voxel_links::trace_links(&voxel, faces, options.boundary_links, &cancelled)?;
    let fluid = voxel_links::trace_fluid_links(&voxel, options.fluid_links, &cancelled)?;
    let connectivity = voxel_port_graph::analyze(
        voxel.mask(),
        grid.dimensions,
        &fluid.links,
        &boundary.links,
        options.pressure.port_ids,
        options.pressure.limits,
        &cancelled,
    )?;
    let clear_fluid_components = connectivity.components.len();
    drop(connectivity);
    let mut unresolved_boundary_links = 0usize;
    for (i, link) in boundary.links.iter().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if !matches!(
            link.classification,
            Classification::Label(FaceLabel::Wall | FaceLabel::Port(_))
        ) {
            unresolved_boundary_links += 1;
        }
    }
    let mut mapping = map_pressure_nodes(
        config,
        voxel.mask(),
        ClassifiedLinks {
            boundary: &boundary.links,
            fluid: &fluid.links,
            face_labels: faces,
        },
        options.pressure,
        &cancelled,
    )?;
    if unresolved_boundary_links != 0 || clear_fluid_components != 1 {
        mapping.pressure_domain = None;
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(CutPressureMapping {
        domain_index,
        labels: faces,
        voxel,
        boundary,
        fluid,
        mapping,
        unresolved_boundary_links,
        clear_fluid_components,
    })
}
