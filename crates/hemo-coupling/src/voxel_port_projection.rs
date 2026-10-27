//! Descriptive surface projection and pressure-node sampling diagnostics.
//! The grid-area proxy is not a boundary quadrature or an acceptance rule.
use hemo_core::{Error, Result};
use hemo_geom::voxel_links::FaceLabel;
use hemo_solver_3d::voxel::sparse::pressure::BoundaryNode;
use std::collections::{BTreeMap, BTreeSet};

/// Area vectors and labels must use the same source-face order, in SI units.
/// Source-face identity and mapped-node provenance are the caller's responsibility.
pub struct Input<'a> {
    pub dimensions: [usize; 3],
    pub spacing_m: f64,
    pub face_area_vectors_m2: &'a [[f64; 3]],
    pub face_labels: &'a [FaceLabel],
    pub nodes: &'a [BoundaryNode],
    pub port_ids: &'a [u32],
}
#[derive(Debug, Clone)]
pub struct PortProjection {
    pub port_id: u32,
    pub source_face_count: usize,
    pub source_area_m2: f64,
    pub projected_area_m2: [f64; 3],
    pub node_axis_counts: [usize; 3],
    pub node_area_proxy_m2: [f64; 3],
    pub proxy_to_projection: [Option<f64>; 3],
    pub source_area_in_grid_squares: f64,
}

/// Computes descriptive projections. Does not establish source geometry,
/// quadrature validity, sufficient resolution, or permission to run a solver.
pub fn diagnose(input: Input<'_>, cancelled: impl Fn() -> bool) -> Result<Vec<PortProjection>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let Input {
        dimensions: dims,
        spacing_m: h,
        face_area_vectors_m2: vectors,
        face_labels: labels,
        nodes,
        port_ids,
    } = input;
    let cells = dims
        .iter()
        .try_fold(1usize, |a, n| a.checked_mul(*n))
        .ok_or(Error::ResourceLimit("projection dimensions"))?;
    if dims.iter().any(|&n| n < 3)
        || cells > u32::MAX as usize
        || !h.is_finite()
        || h <= 0.
        || !(h * h).is_finite()
        || h * h == 0.
        || vectors.len() != labels.len()
        || port_ids.is_empty()
    {
        return Err(Error::InvalidInput("projection input"));
    }
    if vectors.len() > 1_000_000 || nodes.len() > 1_000_000 || port_ids.len() > 100_000 {
        return Err(Error::ResourceLimit("projection input size"));
    }
    let mut ports = BTreeMap::new();
    for &port_id in port_ids {
        if ports
            .insert(
                port_id,
                PortProjection {
                    port_id,
                    source_face_count: 0,
                    source_area_m2: 0.,
                    projected_area_m2: [0.; 3],
                    node_axis_counts: [0; 3],
                    node_area_proxy_m2: [0.; 3],
                    proxy_to_projection: [None; 3],
                    source_area_in_grid_squares: 0.,
                },
            )
            .is_some()
        {
            return Err(Error::InvalidInput("projection duplicate port"));
        }
    }
    for (i, (a, label)) in vectors.iter().zip(labels).enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let area = a[0].hypot(a[1]).hypot(a[2]);
        if !area.is_finite() || area <= 0. {
            return Err(Error::InvalidInput("projection area vector"));
        }
        match label {
            FaceLabel::Wall => (),
            FaceLabel::Unspecified => {
                return Err(Error::InvalidInput("projection unspecified face"));
            }
            FaceLabel::Port(p) => {
                let record = ports
                    .get_mut(p)
                    .ok_or(Error::InvalidInput("projection unknown face port"))?;
                record.source_face_count += 1;
                record.source_area_m2 += area;
                for (sum, v) in record.projected_area_m2.iter_mut().zip(a) {
                    *sum += v.abs();
                }
            }
        }
    }
    let mut seen = BTreeSet::new();
    for (i, node) in nodes.iter().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let index = node.dense_index as usize;
        let inside = node.adjacent_interior_dense_index as usize;
        if index >= cells || inside >= cells || !seen.insert(index) {
            return Err(Error::InvalidInput("projection node index"));
        }
        let coords = |x: usize| [x % dims[0], x / dims[0] % dims[1], x / (dims[0] * dims[1])];
        let a = coords(index);
        let b = coords(inside);
        let diff = std::array::from_fn::<_, 3, _>(|j| a[j].abs_diff(b[j]));
        if diff.iter().sum::<usize>() != 1 {
            return Err(Error::InvalidInput("projection node adjacency"));
        }
        let axis = diff.iter().position(|&d| d == 1).expect("one axis");
        ports
            .get_mut(&node.port_id)
            .ok_or(Error::InvalidInput("projection unknown node port"))?
            .node_axis_counts[axis] += 1;
    }
    for port in ports.values_mut() {
        port.source_area_in_grid_squares = port.source_area_m2 / (h * h);
        for axis in 0..3 {
            port.node_area_proxy_m2[axis] = port.node_axis_counts[axis] as f64 * h * h;
            if port.projected_area_m2[axis] > 0. {
                port.proxy_to_projection[axis] =
                    Some(port.node_area_proxy_m2[axis] / port.projected_area_m2[axis]);
            }
        }
        if !port.source_area_in_grid_squares.is_finite()
            || port.node_area_proxy_m2.iter().any(|v| !v.is_finite())
            || port
                .proxy_to_projection
                .iter()
                .flatten()
                .any(|v| !v.is_finite())
        {
            return Err(Error::Numerical("projection overflow"));
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(ports.into_values().collect())
}
