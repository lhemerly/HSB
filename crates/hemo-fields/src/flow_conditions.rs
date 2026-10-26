//! Lift an explicitly supplied port shape and signed flow into SI nodal velocity.
//! This prescribes kinematics only: no pressure or interior flow is inferred.
use std::collections::{BTreeMap, BTreeSet};

use hemo_core::uom::si::{velocity::meter_per_second, volume_rate::cubic_meter_per_second};
use hemo_core::{Error, Result, Velocity, VolumeRate};

use crate::{
    Sum, dot,
    ports::{BoundaryPartition, BoundaryRole},
};

#[derive(Debug, Clone, Copy)]
pub struct ProfileNode {
    pub vertex: u32,
    /// Dimensionless shape vector in mesh coordinates. Overall nonzero scaling
    /// is immaterial; relative magnitudes and directions define the profile.
    pub shape: [f64; 3],
}

#[derive(Debug, Clone, Copy)]
pub struct FlowProfileLimits {
    pub maximum_profile_nodes: usize,
    /// Construction visits the exterior once and the port three times.
    pub maximum_boundary_face_visits: usize,
    /// abs(integral(s.n dA)) / area after normalizing the largest shape norm to 1.
    pub minimum_flux_efficiency: f64,
    /// Applied to the normalized shape on every incident symmetry face.
    pub symmetry_normal_tolerance: f64,
    pub relative_flow_tolerance: f64,
    pub maximum_speed: Velocity,
}
impl Default for FlowProfileLimits {
    fn default() -> Self {
        Self {
            maximum_profile_nodes: 100_000,
            maximum_boundary_face_visits: 4_000_000,
            minimum_flux_efficiency: 1e-8,
            symmetry_normal_tolerance: 1e-12,
            relative_flow_tolerance: 1e-12,
            maximum_speed: Velocity::new::<meter_per_second>(100.),
        }
    }
}

/// A reusable shape tied to one immutable port/mesh partition. Node order is
/// ascending original mesh vertex ID, regardless of the supplied ordering.
#[derive(Debug)]
pub struct PortFlowProfile<'a> {
    partition: &'a BoundaryPartition<'a>,
    port_index: usize,
    vertices: Vec<u32>,
    shapes: Vec<[f64; 3]>,
    face_nodes: Vec<[usize; 3]>,
    normal_flux_area_m2: f64,
    maximum_symmetry_normal_component: f64,
    limits: FlowProfileLimits,
}

#[derive(Debug)]
pub struct FlowPrescription<'a> {
    profile: &'a PortFlowProfile<'a>,
    velocity: Vec<[Velocity; 3]>,
    requested_flow: VolumeRate,
    achieved_flow: VolumeRate,
    maximum_speed: Velocity,
}
impl<'a> FlowPrescription<'a> {
    pub fn profile(&self) -> &'a PortFlowProfile<'a> {
        self.profile
    }
    pub fn vertex_ids(&self) -> &[u32] {
        &self.profile.vertices
    }
    pub fn velocity(&self) -> &[[Velocity; 3]] {
        &self.velocity
    }
    pub fn requested_outward_flow(&self) -> VolumeRate {
        self.requested_flow
    }
    pub fn achieved_outward_flow(&self) -> VolumeRate {
        self.achieved_flow
    }
    pub fn maximum_speed(&self) -> Velocity {
        self.maximum_speed
    }
}

impl<'a> PortFlowProfile<'a> {
    pub fn new(
        partition: &'a BoundaryPartition<'a>,
        port_id: u32,
        nodes: Vec<ProfileNode>,
        limits: FlowProfileLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        check(&cancelled)?;
        if limits.maximum_profile_nodes == 0
            || limits.maximum_boundary_face_visits == 0
            || !limits.minimum_flux_efficiency.is_finite()
            || !(0.0..=1.0).contains(&limits.minimum_flux_efficiency)
            || limits.minimum_flux_efficiency == 0.
            || !limits.symmetry_normal_tolerance.is_finite()
            || !(0.0..1.0).contains(&limits.symmetry_normal_tolerance)
            || !limits.relative_flow_tolerance.is_finite()
            || !(0.0..1.0).contains(&limits.relative_flow_tolerance)
            || limits.relative_flow_tolerance == 0.
            || !limits.maximum_speed.value.is_finite()
            || limits.maximum_speed.value <= 0.
        {
            return Err(Error::InvalidInput("flow profile limits"));
        }
        let port_index = partition
            .ports()
            .binary_search_by_key(&port_id, |p| p.id())
            .map_err(|_| Error::InvalidInput("unknown flow profile port"))?;
        let faces = partition.ports()[port_index].boundary_faces();
        let mesh = partition.mesh();
        if nodes.len() > limits.maximum_profile_nodes
            || faces
                .len()
                .checked_mul(3)
                .and_then(|n| n.checked_add(mesh.boundary_faces().len()))
                .is_none_or(|n| n > limits.maximum_boundary_face_visits)
        {
            return Err(Error::ResourceLimit("flow profile construction"));
        }
        let mut expected = BTreeSet::new();
        for (i, &face) in faces.iter().enumerate() {
            if i % 4096 == 0 {
                check(&cancelled)?;
            }
            expected.extend(mesh.boundary_faces()[face as usize].vertices());
            if expected.len() > limits.maximum_profile_nodes {
                return Err(Error::ResourceLimit("flow profile port vertices"));
            }
        }
        if nodes.len() != expected.len() {
            return Err(Error::InvalidInput(
                "flow shape must cover every port vertex",
            ));
        }
        let mut values = BTreeMap::new();
        let mut peak = 0.0_f64;
        for (i, node) in nodes.into_iter().enumerate() {
            if i % 4096 == 0 {
                check(&cancelled)?;
            }
            if !expected.contains(&node.vertex)
                || node.shape.iter().any(|v| !v.is_finite())
                || values.insert(node.vertex, node.shape).is_some()
            {
                return Err(Error::InvalidInput("invalid or duplicate flow shape node"));
            }
            peak = node.shape.iter().fold(peak, |p, v| p.max(v.abs()));
        }
        if peak == 0. {
            return Err(Error::InvalidInput("zero flow profile shape"));
        }
        // Divide directly (rather than multiply by 1/peak) so subnormal/small
        // input shapes do not overflow an otherwise unnecessary reciprocal.
        for shape in values.values_mut() {
            *shape = shape.map(|v| v / peak);
        }
        // Now every component is bounded by 1, so a finite raw vector whose
        // mathematical norm exceeds f64::MAX can still be normalized safely.
        let peak_norm = values.values().map(|&v| norm(v)).fold(0., f64::max);
        for shape in values.values_mut() {
            *shape = shape.map(|v| v / peak_norm);
        }
        let mut maximum_symmetry_normal_component = 0.0_f64;
        for (i, (face, role)) in mesh
            .boundary_faces()
            .iter()
            .zip(partition.roles())
            .enumerate()
        {
            if i % 4096 == 0 {
                check(&cancelled)?;
            }
            for id in face.vertices() {
                if let Some(&shape) = values.get(&id) {
                    match role {
                        BoundaryRole::Wall => {
                            if shape.iter().any(|&x| x != 0.) {
                                return Err(Error::InvalidInput(
                                    "flow shape violates a no-slip wall",
                                ));
                            }
                        }
                        BoundaryRole::Port(other) if *other != port_id => {
                            if shape.iter().any(|&x| x != 0.) {
                                return Err(Error::InvalidInput(
                                    "independent ports require a zero shared-rim shape",
                                ));
                            }
                        }
                        BoundaryRole::Symmetry => {
                            let normal = dot(shape, face.outward_normal()).abs();
                            if normal > limits.symmetry_normal_tolerance {
                                return Err(Error::InvalidInput(
                                    "flow shape crosses an incident symmetry face",
                                ));
                            }
                            maximum_symmetry_normal_component =
                                maximum_symmetry_normal_component.max(normal);
                        }
                        BoundaryRole::Port(_) => {}
                    }
                }
            }
        }
        let (vertices, shapes): (Vec<_>, Vec<_>) = values.into_iter().unzip();
        let mut face_nodes = Vec::with_capacity(faces.len());
        for (i, &face) in faces.iter().enumerate() {
            if i % 4096 == 0 {
                check(&cancelled)?;
            }
            face_nodes.push(mesh.boundary_faces()[face as usize].vertices().map(|id| {
                vertices
                    .binary_search(&id)
                    .expect("validated complete shape")
            }));
        }
        let normal_flux_area_m2 = flux(
            partition,
            port_index,
            &face_nodes,
            |i| shapes[i],
            &cancelled,
        )?;
        let efficiency = normal_flux_area_m2.abs() / partition.ports()[port_index].area_m2();
        if !efficiency.is_finite() || efficiency < limits.minimum_flux_efficiency {
            return Err(Error::InvalidInput(
                "flow shape has insufficient normal flux",
            ));
        }
        check(&cancelled)?;
        Ok(Self {
            partition,
            port_index,
            vertices,
            shapes,
            face_nodes,
            normal_flux_area_m2,
            maximum_symmetry_normal_component,
            limits,
        })
    }

    pub fn partition(&self) -> &'a BoundaryPartition<'a> {
        self.partition
    }
    pub fn port_id(&self) -> u32 {
        self.partition.ports()[self.port_index].id()
    }
    pub fn vertex_ids(&self) -> &[u32] {
        &self.vertices
    }
    pub fn normalized_shape(&self) -> &[[f64; 3]] {
        &self.shapes
    }
    pub fn normal_flux_area_m2(&self) -> f64 {
        self.normal_flux_area_m2
    }
    pub fn maximum_symmetry_normal_component(&self) -> f64 {
        self.maximum_symmetry_normal_component
    }
    pub fn limits(&self) -> FlowProfileLimits {
        self.limits
    }

    /// Positive flow leaves the 3D domain. Reversal changes the velocity sign,
    /// never the port identity. No values on other nodes are invented.
    pub fn prescribe(
        &self,
        outward_flow: VolumeRate,
        cancelled: impl Fn() -> bool,
    ) -> Result<FlowPrescription<'_>> {
        check(&cancelled)?;
        if !outward_flow.value.is_finite() {
            return Err(Error::InvalidInput("finite prescribed flow required"));
        }
        let scale = outward_flow.value / self.normal_flux_area_m2;
        if !scale.is_finite() {
            return Err(Error::Numerical("flow profile scaling overflow"));
        }
        if scale.abs() > self.limits.maximum_speed.value {
            return Err(Error::InvalidInput("flow exceeds profile speed limit"));
        }
        let mut velocity = Vec::with_capacity(self.shapes.len());
        let mut maximum = 0.0_f64;
        for (i, shape) in self.shapes.iter().enumerate() {
            if i % 4096 == 0 {
                check(&cancelled)?;
            }
            let value = shape.map(|v| v * scale);
            let speed = norm(value);
            if !speed.is_finite() {
                return Err(Error::Numerical("prescribed boundary velocity overflow"));
            }
            if speed > self.limits.maximum_speed.value {
                return Err(Error::InvalidInput("flow exceeds profile speed limit"));
            }
            maximum = maximum.max(speed);
            velocity.push(value.map(Velocity::new::<meter_per_second>));
        }
        let achieved = flux(
            self.partition,
            self.port_index,
            &self.face_nodes,
            |i| velocity[i].map(|v| v.value),
            &cancelled,
        )?;
        if (achieved - outward_flow.value).abs()
            > self.limits.relative_flow_tolerance * outward_flow.value.abs()
        {
            return Err(Error::Numerical("prescribed boundary flow tolerance"));
        }
        check(&cancelled)?;
        Ok(FlowPrescription {
            profile: self,
            velocity,
            requested_flow: outward_flow,
            achieved_flow: VolumeRate::new::<cubic_meter_per_second>(achieved),
            maximum_speed: Velocity::new::<meter_per_second>(maximum),
        })
    }
}

fn flux(
    partition: &BoundaryPartition<'_>,
    port: usize,
    face_nodes: &[[usize; 3]],
    values: impl Fn(usize) -> [f64; 3],
    cancelled: &impl Fn() -> bool,
) -> Result<f64> {
    let mut total = Sum::default();
    for (i, (&id, &nodes)) in partition.ports()[port]
        .boundary_faces()
        .iter()
        .zip(face_nodes)
        .enumerate()
    {
        if i % 4096 == 0 {
            check(cancelled)?;
        }
        let face = partition.mesh().boundary_faces()[id as usize];
        let vectors = nodes.map(&values);
        let mean = std::array::from_fn(|axis| vectors.iter().map(|v| v[axis] / 3.).sum());
        total.add(face.area_m2() * dot(mean, face.outward_normal()));
    }
    let value = total.value();
    if !value.is_finite() {
        return Err(Error::Numerical("boundary profile flux overflow"));
    }
    Ok(value)
}
fn check(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}
fn norm(v: [f64; 3]) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}
