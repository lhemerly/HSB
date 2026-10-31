//! Conservative boundary observations for coupling supplied SI volume fields.
//! Labels and nodal ordering are explicit. No model inference, boundary repair,
//! pressure gauge selection, or circuit time integration occurs here.
use std::collections::{BTreeMap, BTreeSet};

use hemo_core::{Error, Pressure, Result, Velocity};
use hemo_geom::{tetra_cut_labels::CutLabels, volume::TetrahedralMesh, voxel_links::FaceLabel};

use super::{Sum, dot};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BoundaryRole {
    Wall,
    Symmetry,
    /// A connected disk of external triangles, with a caller-owned identity.
    /// Flow sign is measured at observation time; reversal does not relabel it.
    Port(u32),
}

#[derive(Debug, Clone, Copy)]
pub struct PortLimits {
    pub maximum_boundary_faces: usize,
    pub maximum_ports: usize,
    pub maximum_port_edge_visits: usize,
}
impl Default for PortLimits {
    fn default() -> Self {
        Self {
            maximum_boundary_faces: 1_000_000,
            maximum_ports: 4096,
            maximum_port_edge_visits: 3_000_000,
        }
    }
}

#[derive(Debug)]
pub struct PortPatch {
    id: u32,
    faces: Vec<u32>,
    area_m2: f64,
}
impl PortPatch {
    pub fn id(&self) -> u32 {
        self.id
    }
    pub fn boundary_faces(&self) -> &[u32] {
        &self.faces
    }
    pub fn area_m2(&self) -> f64 {
        self.area_m2
    }
}

/// Exhaustive, immutable face roles tied to the exact borrowed volume mesh.
#[derive(Debug)]
pub struct BoundaryPartition<'a> {
    mesh: &'a TetrahedralMesh,
    roles: Vec<BoundaryRole>,
    patches: Vec<PortPatch>,
    face_to_port: Vec<Option<usize>>,
}

#[derive(Debug, Clone, Copy)]
pub struct PortObservation {
    pub id: u32,
    pub area_m2: f64,
    /// Positive out of the 3D fluid domain, negative into it.
    pub outward_flow_m3_s: f64,
    /// Integral of pressure over area, divided by area. Uses the supplied gauge.
    pub area_mean_pressure_pa: f64,
    /// Exact P1 pressure/velocity integral of p u.n, in watts. This is not in
    /// general mean_pressure * flow, and can be nonzero at zero net flow.
    /// It excludes kinetic-energy transport and viscous work.
    pub outward_pressure_power_w: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct ClosedBoundaryObservation {
    pub outward_flow_m3_s: f64,
    /// Largest absolute nodal u.n over this role's faces. A zero value proves
    /// zero normal P1 velocity everywhere on those planar triangles.
    pub maximum_nodal_normal_speed_m_s: f64,
}

#[derive(Debug)]
pub struct BoundaryObservation<'a> {
    partition: &'a BoundaryPartition<'a>,
    /// Ascending caller-owned port ID, independent of the sign of flow.
    ports: Vec<PortObservation>,
    wall: ClosedBoundaryObservation,
    symmetry: ClosedBoundaryObservation,
    net_outward_flow_m3_s: f64,
    net_outward_pressure_power_w: f64,
}
impl<'a> BoundaryObservation<'a> {
    pub fn partition(&self) -> &'a BoundaryPartition<'a> {
        self.partition
    }
    pub fn ports(&self) -> &[PortObservation] {
        &self.ports
    }
    pub fn wall(&self) -> ClosedBoundaryObservation {
        self.wall
    }
    pub fn symmetry(&self) -> ClosedBoundaryObservation {
        self.symmetry
    }
    pub fn net_outward_flow_m3_s(&self) -> f64 {
        self.net_outward_flow_m3_s
    }
    pub fn net_outward_pressure_power_w(&self) -> f64 {
        self.net_outward_pressure_power_w
    }
}

impl<'a> BoundaryPartition<'a> {
    /// Build a physical-field partition for one domain of a labeled selected
    /// cut. Caller-supplied wall and port classifications are retained, and
    /// each port is independently checked for the required disk topology.
    /// No symmetry roles or physical boundary conditions are inferred.
    pub fn from_cut_labels(
        labels: &CutLabels<'a, '_>,
        domain_index: usize,
        limits: PortLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        check_cancel(&cancelled)?;
        let domain = labels
            .cut()
            .domains()
            .get(domain_index)
            .ok_or(Error::InvalidInput("cut partition domain"))?;
        let source = labels
            .domains()
            .get(domain_index)
            .ok_or(Error::InvalidInput("cut partition labels"))?;
        if source.len() > limits.maximum_boundary_faces {
            return Err(Error::ResourceLimit("boundary partition faces"));
        }
        let mut roles = Vec::with_capacity(source.len());
        for (i, label) in source.iter().enumerate() {
            if i % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            roles.push(match label {
                FaceLabel::Wall => BoundaryRole::Wall,
                FaceLabel::Port(id) => BoundaryRole::Port(*id),
                FaceLabel::Unspecified => {
                    return Err(Error::InvalidInput("unspecified cut partition label"));
                }
            });
        }
        Self::new(domain.mesh(), roles, limits, cancelled)
    }

    pub fn new(
        mesh: &'a TetrahedralMesh,
        roles: Vec<BoundaryRole>,
        limits: PortLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        check_cancel(&cancelled)?;
        let count = mesh.boundary_faces().len();
        if count > limits.maximum_boundary_faces || count > u32::MAX as usize {
            return Err(Error::ResourceLimit("boundary partition faces"));
        }
        if roles.len() != count {
            return Err(Error::InvalidInput("boundary roles must cover every face"));
        }
        let mut groups = BTreeMap::<u32, Vec<u32>>::new();
        let mut visits = 0usize;
        for (i, role) in roles.iter().enumerate() {
            if i % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            if let BoundaryRole::Port(id) = role {
                if !groups.contains_key(id) && groups.len() >= limits.maximum_ports {
                    return Err(Error::ResourceLimit("boundary partition ports"));
                }
                visits = visits
                    .checked_add(3)
                    .filter(|&n| n <= limits.maximum_port_edge_visits)
                    .ok_or(Error::ResourceLimit("port topology edge work"))?;
                groups.entry(*id).or_default().push(i as u32);
            }
        }
        let mut patches = Vec::with_capacity(groups.len());
        let mut face_to_port = vec![None; count];
        for (id, faces) in groups {
            check_cancel(&cancelled)?;
            let area_m2 = disk_area(mesh, &faces, &cancelled)?;
            for &face in &faces {
                face_to_port[face as usize] = Some(patches.len());
            }
            patches.push(PortPatch { id, faces, area_m2 });
        }
        check_cancel(&cancelled)?;
        Ok(Self {
            mesh,
            roles,
            patches,
            face_to_port,
        })
    }

    pub fn mesh(&self) -> &'a TetrahedralMesh {
        self.mesh
    }
    pub fn roles(&self) -> &[BoundaryRole] {
        &self.roles
    }
    pub fn ports(&self) -> &[PortPatch] {
        &self.patches
    }

    /// Arrays use this mesh's original vertex order, metres/second and pascals.
    /// Pressure is required; no conversion of unspecified surrogate units is
    /// implicit. The operation returns all observations or an error atomically.
    pub fn observe(
        &self,
        velocity: &[[Velocity; 3]],
        pressure: &[Pressure],
        cancelled: impl Fn() -> bool,
    ) -> Result<BoundaryObservation<'_>> {
        check_cancel(&cancelled)?;
        if velocity.len() != self.mesh.vertices_m().len() || pressure.len() != velocity.len() {
            return Err(Error::InvalidInput("port nodal field dimensions"));
        }
        for (i, (u, p)) in velocity.iter().zip(pressure).enumerate() {
            if i % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            if !p.value.is_finite() || u.iter().any(|v| !v.value.is_finite()) {
                return Err(Error::InvalidInput("port fields must be finite"));
            }
        }
        let mut ports: Vec<[Sum; 3]> = (0..self.patches.len())
            .map(|_| std::array::from_fn(|_| Sum::default()))
            .collect();
        let mut closed: [Sum; 2] = std::array::from_fn(|_| Sum::default());
        let mut closed_max = [0.0_f64; 2];
        let mut net_flow = Sum::default();
        let mut net_power = Sum::default();
        for (i, face) in self.mesh.boundary_faces().iter().enumerate() {
            if i % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            let ids = face.vertices().map(|id| id as usize);
            let n = face.outward_normal();
            let u = ids.map(|id| velocity[id].map(|v| v.value));
            let p = ids.map(|id| pressure[id].value);
            let mean_u = std::array::from_fn(|j| u.iter().map(|v| v[j] / 3.).sum());
            let mean_p = p.iter().map(|p| p / 3.).sum::<f64>();
            let flow = face.area_m2() * dot(mean_u, n);
            // Three edge midpoints integrate a quadratic on a triangle exactly.
            // p and u.n are both P1, so their product requires this degree-2 rule.
            let mut power = Sum::default();
            for [a, b] in [[0, 1], [1, 2], [2, 0]] {
                let pm = 0.5 * p[a] + 0.5 * p[b];
                let um = std::array::from_fn(|j| 0.5 * u[a][j] + 0.5 * u[b][j]);
                power.add((pm * (face.area_m2() / 3.)) * dot(um, n));
            }
            let power = power.value();
            if !flow.is_finite() || !mean_p.is_finite() || !power.is_finite() {
                return Err(Error::Numerical("port face integral overflow"));
            }
            net_flow.add(flow);
            net_power.add(power);
            if let Some(port) = self.face_to_port[i] {
                ports[port][0].add(flow);
                ports[port][1].add(mean_p * (face.area_m2() / self.patches[port].area_m2));
                ports[port][2].add(power);
            } else {
                let group = usize::from(self.roles[i] == BoundaryRole::Symmetry);
                closed[group].add(flow);
                for v in u {
                    let speed = dot(v, n).abs();
                    if !speed.is_finite() {
                        return Err(Error::Numerical("boundary normal speed overflow"));
                    }
                    closed_max[group] = closed_max[group].max(speed);
                }
            }
        }
        let ports: Vec<_> = ports
            .into_iter()
            .zip(&self.patches)
            .map(|(sums, patch)| PortObservation {
                id: patch.id,
                area_m2: patch.area_m2,
                outward_flow_m3_s: sums[0].value(),
                area_mean_pressure_pa: sums[1].value(),
                outward_pressure_power_w: sums[2].value(),
            })
            .collect();
        let closed = std::array::from_fn::<_, 2, _>(|i| ClosedBoundaryObservation {
            outward_flow_m3_s: closed[i].value(),
            maximum_nodal_normal_speed_m_s: closed_max[i],
        });
        let (flow, power) = (net_flow.value(), net_power.value());
        if [
            flow,
            power,
            closed[0].outward_flow_m3_s,
            closed[1].outward_flow_m3_s,
        ]
        .iter()
        .any(|v| !v.is_finite())
            || ports.iter().any(|p| {
                [
                    p.outward_flow_m3_s,
                    p.area_mean_pressure_pa,
                    p.outward_pressure_power_w,
                ]
                .iter()
                .any(|v| !v.is_finite())
            })
        {
            return Err(Error::Numerical("integrated port overflow"));
        }
        check_cancel(&cancelled)?;
        Ok(BoundaryObservation {
            partition: self,
            ports,
            wall: closed[0],
            symmetry: closed[1],
            net_outward_flow_m3_s: flow,
            net_outward_pressure_power_w: power,
        })
    }
}

fn check_cancel(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

fn root(parents: &mut [usize], mut i: usize) -> usize {
    while parents[i] != i {
        parents[i] = parents[parents[i]];
        i = parents[i];
    }
    i
}

fn disk_area(mesh: &TetrahedralMesh, faces: &[u32], cancelled: &impl Fn() -> bool) -> Result<f64> {
    let mut vertices = BTreeSet::new();
    let mut edges = BTreeMap::<[u32; 2], (usize, usize)>::new();
    let mut parents: Vec<_> = (0..faces.len()).collect();
    let mut area = Sum::default();
    for (i, &face) in faces.iter().enumerate() {
        if i % 4096 == 0 {
            check_cancel(cancelled)?;
        }
        let face = mesh.boundary_faces()[face as usize];
        area.add(face.area_m2());
        let ids = face.vertices();
        vertices.extend(ids);
        for [a, b] in [[0, 1], [1, 2], [2, 0]] {
            let key = [ids[a].min(ids[b]), ids[a].max(ids[b])];
            if let Some((other, count)) = edges.get_mut(&key) {
                *count += 1;
                let (left, right) = (root(&mut parents, *other), root(&mut parents, i));
                parents[left] = right;
            } else {
                edges.insert(key, (i, 1));
            }
        }
    }
    let component = root(&mut parents, 0);
    for i in 0..faces.len() {
        if i % 4096 == 0 {
            check_cancel(cancelled)?;
        }
        if root(&mut parents, i) != component {
            return Err(Error::InvalidInput("a port must be edge-connected"));
        }
    }
    let mut rim = BTreeMap::<u32, usize>::new();
    for (i, (edge, (_, count))) in edges.iter().enumerate() {
        if i % 4096 == 0 {
            check_cancel(cancelled)?;
        }
        if *count == 1 {
            for &v in edge {
                *rim.entry(v).or_default() += 1;
            }
        }
    }
    // The ambient boundary is an oriented two-manifold. Edge connectivity,
    // degree-2 boundary vertices and Euler characteristic 1 select a disk.
    if rim.is_empty()
        || rim.values().any(|&degree| degree != 2)
        || vertices.len().checked_add(faces.len()) != edges.len().checked_add(1)
    {
        return Err(Error::InvalidInput("a port must be a manifold disk"));
    }
    let area = area.value();
    if !area.is_finite() || area <= 0.0 {
        return Err(Error::Numerical("port area overflow"));
    }
    Ok(area)
}
