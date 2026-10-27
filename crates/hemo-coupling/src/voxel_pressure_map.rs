//! Conservative source-link to compact pressure-node candidate mapping.
//! This performs no anatomical, port-area or physical-accuracy validation.
use hemo_core::{Error, Result};
use hemo_geom::{
    voxel_links::{BoundaryLink, Classification, FaceLabel, FluidLink, FluidLinkClassification},
    voxel_port_graph,
};
use hemo_solver_3d::{
    Config, DIRECTIONS, OPPOSITE,
    voxel::sparse::{
        SparseDomain,
        pressure::{BoundaryNode, PressureDomain},
    },
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Rejection {
    OuterGrid,
    MultiplePorts,
    MixedOrUnresolved,
    NoAxis,
    MultipleAxes,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Candidate {
    pub dense_index: u32,
    pub port_ids: Vec<u32>,
    pub reason: Option<Rejection>,
    pub interior_dense_index: Option<u32>,
    pub incident_links: usize,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PortCoverage {
    pub port_id: u32,
    pub candidate_nodes: usize,
    pub admitted_nodes: usize,
    pub meets_minimum: bool,
}
#[derive(Debug)]
pub struct Mapping {
    pub pressure_domain: Option<PressureDomain>,
    pub augmented_mask: Vec<u8>,
    pub blocked_links: Vec<u32>,
    pub nodes: Vec<BoundaryNode>,
    pub candidates: Vec<Candidate>,
    pub ports: Vec<PortCoverage>,
    pub original_blocked_pairs: usize,
}
#[derive(Default)]
struct Group {
    ports: BTreeSet<u32>,
    incident: usize,
    mixed: bool,
    axes: Vec<u32>,
}
fn target(index: usize, d: [i8; 3], dims: [usize; 3]) -> Option<usize> {
    let p = [
        index % dims[0],
        index / dims[0] % dims[1],
        index / (dims[0] * dims[1]),
    ];
    let mut x = [0usize; 3];
    for j in 0..3 {
        let v = p[j] as isize + isize::from(d[j]);
        if v < 0 || v >= dims[j] as isize {
            return None;
        }
        x[j] = v as usize;
    }
    Some((x[2] * dims[1] + x[1]) * dims[0] + x[0])
}
fn outer(i: usize, d: [usize; 3]) -> bool {
    let x = [i % d[0], i / d[0] % d[1], i / (d[0] * d[1])];
    x.iter().zip(d).any(|(&v, n)| v == 0 || v + 1 == n)
}

/// Source records must be complete and correspond to this mask and face-label
/// order. Geometric intersection validity remains the caller's responsibility.
/// `minimum_nodes_per_port` is an explicit engineering policy, not a validated
/// physiological threshold. Incomplete coverage yields a mapping with no domain.
#[derive(Clone, Copy)]
pub struct ClassifiedLinks<'a> {
    pub boundary: &'a [BoundaryLink],
    pub fluid: &'a [FluidLink],
    pub face_labels: &'a [FaceLabel],
}
#[derive(Clone, Copy)]
pub struct MappingOptions<'a> {
    pub port_ids: &'a [u32],
    pub minimum_nodes_per_port: usize,
    pub limits: voxel_port_graph::Limits,
}
pub fn map_pressure_nodes(
    config: Config,
    mask: &[u8],
    links: ClassifiedLinks<'_>,
    options: MappingOptions<'_>,
    cancelled: impl Fn() -> bool,
) -> Result<Mapping> {
    let ClassifiedLinks {
        boundary,
        fluid,
        face_labels,
    } = links;
    let MappingOptions {
        port_ids,
        minimum_nodes_per_port,
        limits,
    } = options;
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if minimum_nodes_per_port == 0 || minimum_nodes_per_port > 500_000 || port_ids.is_empty() {
        return Err(Error::InvalidInput("pressure mapping minimum or ports"));
    }
    let dims = config.dimensions;
    let graph =
        voxel_port_graph::analyze(mask, dims, fluid, boundary, port_ids, limits, &cancelled)?;
    drop(graph);
    for (i, &v) in mask.iter().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if v == 1 && outer(i, dims) {
            return Err(Error::Unsupported("pressure mapping outer fluid cell"));
        }
    }
    for (i, l) in boundary.iter().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if let Classification::Label(label) = l.classification {
            let face = l.face.ok_or(Error::InvalidInput("pressure mapping face"))?;
            if face_labels.get(face) != Some(&label) {
                return Err(Error::InvalidInput("pressure mapping face label"));
            }
        }
    }
    let mut groups: BTreeMap<usize, Group> = BTreeMap::new();
    for (i, l) in boundary.iter().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if let Classification::Label(FaceLabel::Port(p)) = l.classification {
            let j = target(l.voxel_index, l.direction, dims)
                .ok_or(Error::InvalidInput("pressure mapping wrapped port"))?;
            groups.entry(j).or_default().ports.insert(p);
        }
    }
    for (i, l) in boundary.iter().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let group = target(l.voxel_index, l.direction, dims).and_then(|j| groups.get_mut(&j));
        if let Some(g) = group {
            g.incident += 1;
            let same = matches!(l.classification,Classification::Label(FaceLabel::Port(p)) if g.ports.len()==1 && g.ports.contains(&p));
            if !same {
                g.mixed = true;
            }
            if l.direction.iter().map(|v| i16::from(*v).abs()).sum::<i16>() == 1 {
                g.axes.push(l.voxel_index as u32);
            }
        }
    }
    let mut augmented = mask.to_vec();
    let mut nodes = Vec::new();
    let mut candidates = Vec::with_capacity(groups.len());
    let mut coverage: BTreeMap<u32, (usize, usize)> =
        port_ids.iter().copied().map(|p| (p, (0, 0))).collect();
    for (j, g) in groups {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        for p in &g.ports {
            coverage.get_mut(p).expect("validated declared port").0 += 1;
        }
        let reason = if outer(j, dims) {
            Some(Rejection::OuterGrid)
        } else if g.ports.len() != 1 {
            Some(Rejection::MultiplePorts)
        } else if g.mixed {
            Some(Rejection::MixedOrUnresolved)
        } else if g.axes.is_empty() {
            Some(Rejection::NoAxis)
        } else if g.axes.len() != 1 {
            Some(Rejection::MultipleAxes)
        } else {
            None
        };
        let interior = if reason.is_none() {
            Some(g.axes[0])
        } else {
            None
        };
        if let Some(interior) = interior {
            let port = *g.ports.first().expect("one port");
            augmented[j] = 1;
            nodes.push(BoundaryNode {
                dense_index: j as u32,
                adjacent_interior_dense_index: interior,
                port_id: port,
            });
            coverage.get_mut(&port).expect("declared port").1 += 1;
        }
        candidates.push(Candidate {
            dense_index: j as u32,
            port_ids: g.ports.into_iter().collect(),
            reason,
            interior_dense_index: interior,
            incident_links: g.incident,
        });
    }
    let ports: Vec<_> = coverage
        .into_iter()
        .map(|(p, (candidate_nodes, admitted_nodes))| PortCoverage {
            port_id: p,
            candidate_nodes,
            admitted_nodes,
            meets_minimum: admitted_nodes >= minimum_nodes_per_port,
        })
        .collect();
    let mut blocked = vec![0u32; mask.len()];
    let mut blocked_pairs = 0usize;
    for (i, l) in fluid.iter().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        match l.classification {
            FluidLinkClassification::Clear => continue,
            FluidLinkClassification::PeriodicWrap => {
                return Err(Error::Unsupported("pressure mapping periodic fluid link"));
            }
            _ => {}
        }
        let j = target(l.voxel_index, l.direction, dims)
            .ok_or(Error::InvalidInput("pressure mapping fluid link"))?;
        let q = DIRECTIONS
            .iter()
            .position(|d| *d == l.direction.map(i32::from))
            .filter(|&q| q > 0)
            .ok_or(Error::InvalidInput("pressure mapping direction"))?;
        blocked[l.voxel_index] |= 1 << q;
        blocked[j] |= 1 << OPPOSITE[q];
        blocked_pairs += 1;
    }
    let base = SparseDomain::new(config, &augmented, Some(&blocked), &cancelled)?;
    let pressure_domain = if ports.iter().all(|p| p.meets_minimum) {
        Some(PressureDomain::new(base, &nodes, port_ids, &cancelled)?)
    } else {
        None
    };
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(Mapping {
        pressure_domain,
        augmented_mask: augmented,
        blocked_links: blocked,
        nodes,
        candidates,
        ports,
        original_blocked_pairs: blocked_pairs,
    })
}
