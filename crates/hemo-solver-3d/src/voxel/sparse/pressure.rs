//! Experimental compact pressure nodes with storage-aware port transfers.
//! Only aligned channel behavior is verified; arbitrary mapped ports do not
//! yet have established anatomical, geometric or physical accuracy.
use super::{MAX_FLUID_UPDATES, MAX_STEPS, SparseDomain, SparseState};
use crate::{
    DIRECTIONS, OPPOSITE, Q, WEIGHTS,
    voxel::{CollisionMode, Failure},
};
use hemo_core::{Error, Result};
#[cfg(feature = "gpu")]
pub mod gpu;

use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

#[derive(Clone, Copy, Debug)]
pub struct BoundaryNode {
    pub dense_index: u32,
    pub adjacent_interior_dense_index: u32,
    pub port_id: u32,
}
#[derive(Clone, Copy, Debug)]
pub struct PortPressure {
    pub port_id: u32,
    pub gauge_pa: f64,
}
/// Stable pressure-node topology, using compact indices and caller port IDs.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PressureNodeLayout {
    pub compact_index: usize,
    pub interior_compact_index: usize,
    pub port_id: u32,
    pub cap_fraction: f32,
}
#[derive(Clone, Copy, Debug)]
struct Node {
    compact: usize,
    interior: usize,
    port: usize,
    cap_fraction: f32,
}
#[derive(Debug)]
struct Topology {
    base: SparseDomain,
    nodes: Vec<Node>,
    ports: Vec<u32>,
    boundary_port: Vec<Option<usize>>,
    pressure_scale: f64,
    mass_scale: f64,
}
#[derive(Clone, Debug)]
pub struct PressureDomain {
    inner: Arc<Topology>,
}
impl PressureDomain {
    /// Each node and its adjacent interior cell must already be fluid cells in
    /// the exact compact topology. Only a direct, unblocked, nonwrapping axis
    /// link is accepted; this is structural admission, not geometry validation.
    pub fn new(
        base: SparseDomain,
        nodes: &[BoundaryNode],
        port_ids: &[u32],
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        Self::construct(base, nodes, port_ids, false, None, cancelled)
    }

    /// Experimental alternative allowing an unblocked, nonwrapping face-diagonal
    /// D3Q19 interior link. The same extrapolation is used at a longer neighbor
    /// distance; no boundary-accuracy, anatomical or physiological validation is
    /// implied. The axis-only `new` contract is unchanged.
    pub fn new_with_experimental_diagonal(
        base: SparseDomain,
        nodes: &[BoundaryNode],
        port_ids: &[u32],
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        Self::construct(base, nodes, port_ids, true, None, cancelled)
    }

    /// Experimental bounded interpolation between the updated interior pressure
    /// and the prescribed cap pressure. Fractions are measured from interior
    /// to ghost along the selected link and must be finite in [0.25, 1]. The
    /// caller owns geometry verification and any explicitly reported clamping;
    /// no physical, anatomical or clinical validation is implied.
    pub fn new_with_experimental_fractions(
        base: SparseDomain,
        nodes: &[BoundaryNode],
        port_ids: &[u32],
        fractions: &[f64],
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        Self::construct(base, nodes, port_ids, true, Some(fractions), cancelled)
    }

    fn construct(
        base: SparseDomain,
        nodes: &[BoundaryNode],
        port_ids: &[u32],
        allow_diagonal: bool,
        fractions: Option<&[f64]>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let cfg = base.config();
        if cfg.acceleration_x_m_s2 != 0. {
            return Err(Error::Unsupported("pressure boundary body force"));
        }
        if nodes.is_empty()
            || nodes.len() > base.fluid_cells()
            || port_ids.is_empty()
            || port_ids.len() > nodes.len()
            || port_ids.len() > 100_000
        {
            return Err(Error::InvalidInput("pressure boundary nodes or ports"));
        }
        if fractions.is_some_and(|values| values.len() != nodes.len()) {
            return Err(Error::InvalidInput("pressure boundary fraction count"));
        }
        let ports: BTreeSet<u32> = port_ids.iter().copied().collect();
        if ports.len() != port_ids.len() {
            return Err(Error::InvalidInput("pressure boundary duplicate ports"));
        }
        let ports: Vec<u32> = ports.into_iter().collect();
        let port_lookup: BTreeMap<u32, usize> =
            ports.iter().enumerate().map(|(i, &p)| (p, i)).collect();
        let mut boundary_port = vec![None; base.fluid_cells()];
        let mut mapped = Vec::with_capacity(nodes.len());
        let dims = cfg.dimensions;
        for (i, n) in nodes.iter().enumerate() {
            if i & 4095 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let k = base
                .dense_indices()
                .binary_search(&n.dense_index)
                .map_err(|_| Error::InvalidInput("pressure boundary node not fluid"))?;
            let j = base
                .dense_indices()
                .binary_search(&n.adjacent_interior_dense_index)
                .map_err(|_| Error::InvalidInput("pressure boundary interior not fluid"))?;
            let port = *port_lookup
                .get(&n.port_id)
                .ok_or(Error::InvalidInput("pressure boundary unknown port"))?;
            if boundary_port[k].replace(port).is_some() {
                return Err(Error::InvalidInput("pressure boundary duplicate node"));
            }
            let coords = |raw: u32| {
                let x = raw as usize;
                [x % dims[0], x / dims[0] % dims[1], x / (dims[0] * dims[1])]
            };
            let a = coords(n.dense_index);
            let b = coords(n.adjacent_interior_dense_index);
            let differences = std::array::from_fn::<_, 3, _>(|axis| a[axis].abs_diff(b[axis]));
            let distance = differences.iter().sum::<usize>();
            if differences.iter().any(|&v| v > 1)
                || distance == 0
                || distance > if allow_diagonal { 2 } else { 1 }
            {
                return Err(Error::InvalidInput(
                    "pressure boundary nonadjacent interior",
                ));
            }
            let direction = std::array::from_fn::<_, 3, _>(|axis| b[axis] as i32 - a[axis] as i32);
            let q = DIRECTIONS
                .iter()
                .position(|&d| d == direction)
                .filter(|&q| q > 0)
                .ok_or(Error::InvalidInput("pressure boundary direction"))?;
            if base.pull_sources()[j * Q + q] as usize != k * Q + q
                || base.pull_sources()[k * Q + OPPOSITE[q]] as usize != j * Q + OPPOSITE[q]
            {
                return Err(Error::InvalidInput(
                    "pressure boundary blocked interior link",
                ));
            }
            let fraction = fractions.map_or(1., |values| values[i]);
            if !fraction.is_finite() || !(0.25..=1.).contains(&fraction) {
                return Err(Error::InvalidInput("pressure boundary fraction"));
            }
            mapped.push(Node {
                compact: k,
                interior: j,
                port,
                cap_fraction: fraction as f32,
            });
        }
        if mapped.iter().any(|n| boundary_port[n.interior].is_some()) {
            return Err(Error::InvalidInput(
                "pressure boundary interior is boundary",
            ));
        }
        let mut link_count = vec![0usize; ports.len()];
        for (i, &boundary) in boundary_port.iter().enumerate() {
            if i & 4095 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            if boundary.is_some() {
                continue;
            }
            for q in 1..Q {
                let source = base.pull_sources()[i * Q + q] as usize / Q;
                if let Some(p) = boundary_port[source] {
                    link_count[p] += 1;
                }
            }
        }
        if link_count.contains(&0) {
            return Err(Error::InvalidInput(
                "pressure boundary port without exchange",
            ));
        }
        let pressure_scale = cfg.density_kg_m3 * (cfg.spacing_m / cfg.timestep_s).powi(2) / 3.;
        let mass_scale = cfg.density_kg_m3 * cfg.spacing_m.powi(3);
        if !pressure_scale.is_finite()
            || pressure_scale <= 0.
            || !mass_scale.is_finite()
            || mass_scale <= 0.
            || !(mass_scale / cfg.density_kg_m3 / cfg.timestep_s).is_finite()
        {
            return Err(Error::InvalidInput("pressure boundary unit scale"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Self {
            inner: Arc::new(Topology {
                base,
                nodes: mapped,
                ports,
                boundary_port,
                pressure_scale,
                mass_scale,
            }),
        })
    }
    pub fn base(&self) -> &SparseDomain {
        &self.inner.base
    }
    pub fn port_ids(&self) -> &[u32] {
        &self.inner.ports
    }
    /// Node order is part of the solver topology. This view does not verify
    /// geometric or anatomical suitability.
    pub fn nodes(&self) -> impl ExactSizeIterator<Item = PressureNodeLayout> + '_ {
        self.inner.nodes.iter().map(|node| PressureNodeLayout {
            compact_index: node.compact,
            interior_compact_index: node.interior,
            port_id: self.inner.ports[node.port],
            cap_fraction: node.cap_fraction,
        })
    }
}
fn moments(g: &[f32]) -> Result<(f32, [f32; 3])> {
    let mut delta = super::super::weight_offset();
    let mut momentum = [0f32; 3];
    for (q, &v) in g.iter().enumerate() {
        if !v.is_finite() || f64::from(v) + f64::from(WEIGHTS[q]) <= 0. {
            return Err(Error::Numerical("pressure boundary population"));
        }
        delta += v;
        for (a, x) in momentum.iter_mut().enumerate() {
            *x += v * DIRECTIONS[q][a] as f32;
        }
    }
    let rho = 1. + delta;
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err(Error::Numerical("pressure boundary density"));
    }
    let u = momentum.map(|v| v / rho);
    if u.iter().any(|v| !v.is_finite()) || u.iter().map(|v| v * v).sum::<f32>() >= 0.25 {
        return Err(Error::Numerical("pressure boundary velocity"));
    }
    Ok((delta, u))
}
fn equilibrium(q: usize, delta: f32, u: [f32; 3]) -> f32 {
    let rho = 1. + delta;
    let c = DIRECTIONS[q];
    let cu = c[0] as f32 * u[0] + c[1] as f32 * u[1] + c[2] as f32 * u[2];
    let uu = u.iter().map(|v| v * v).sum::<f32>();
    WEIGHTS[q] * (delta + rho * (3. * cu + 4.5 * cu * cu - 1.5 * uu))
}
fn density(g: &[f32]) -> Result<f64> {
    let mut d = 0.;
    for (q, &x) in g.iter().enumerate() {
        let f = f64::from(x) + f64::from(WEIGHTS[q]);
        if !f.is_finite() || f <= 0. {
            return Err(Error::Numerical("pressure boundary population"));
        }
        d += f;
    }
    if !d.is_finite() || !(0.05..4.).contains(&d) {
        return Err(Error::Numerical("pressure boundary density"));
    }
    Ok(d)
}
#[derive(Clone, Debug)]
pub struct PressureState {
    domain: PressureDomain,
    state: SparseState,
}
#[derive(Clone, Debug)]
pub struct PortTransfer {
    pub port_id: u32,
    pub outward_mass_kg: f64,
    pub outward_nominal_m3_s: f64,
}
/// Transfers implied by the committed populations at the next streaming step.
/// This does not include collision or validate the next pressure target.
#[derive(Clone, Debug)]
pub struct TransferPreview {
    pub end_time_s: f64,
    pub ports: Vec<PortTransfer>,
}
#[derive(Clone, Debug)]
pub struct StepExchange {
    pub end_time_s: f64,
    pub ports: Vec<PortTransfer>,
    pub collision_mass_change_kg: f64,
}
#[derive(Clone, Debug)]
pub struct Diagnostics {
    pub steps: usize,
    pub initial_interior_mass_kg: f64,
    pub final_interior_mass_kg: f64,
    pub mass_balance_residual_kg: f64,
    pub maximum_mach: f64,
    pub exchanges: Vec<StepExchange>,
}
#[derive(Clone, Copy, Debug)]
pub struct Acceptance {
    pub maximum_mach: f64,
    pub maximum_relative_mass_balance_residual: f64,
}
#[derive(Debug)]
pub struct Trial {
    state: PressureState,
    diagnostics: Diagnostics,
}
impl Trial {
    /// Solver-produced diagnostics; editing a cloned report cannot change acceptance.
    ///
    /// ```compile_fail
    /// use hemo_solver_3d::voxel::sparse::pressure::Trial;
    /// fn alter(trial: &mut Trial) {
    ///     trial.diagnostics().maximum_mach = 0.0;
    /// }
    /// ```
    pub fn diagnostics(&self) -> &Diagnostics {
        &self.diagnostics
    }
    pub fn state(&self) -> &PressureState {
        &self.state
    }
    pub fn commit(mut self, limit: Acceptance) -> Result<PressureState> {
        if !limit.maximum_mach.is_finite()
            || !(0. ..=0.15).contains(&limit.maximum_mach)
            || !limit.maximum_relative_mass_balance_residual.is_finite()
            || !(0. ..=0.1).contains(&limit.maximum_relative_mass_balance_residual)
        {
            return Err(Error::InvalidInput("pressure boundary acceptance"));
        }
        if self.diagnostics.maximum_mach > limit.maximum_mach
            || self.diagnostics.mass_balance_residual_kg.abs()
                / self.diagnostics.initial_interior_mass_kg
                > limit.maximum_relative_mass_balance_residual
        {
            return Err(Error::Numerical("pressure boundary trial acceptance"));
        }
        self.state.state.committed = true;
        Ok(self.state)
    }
}
impl PressureState {
    pub fn new(domain: PressureDomain, state: SparseState) -> Result<Self> {
        if !state.is_committed() {
            return Err(Error::InvalidInput("sparse voxel staged state"));
        }
        if !Arc::ptr_eq(&domain.inner.base.inner, &state.domain.inner) {
            return Err(Error::InvalidInput("pressure boundary state topology"));
        }
        for g in state.shifted.chunks_exact(Q) {
            let (_, velocity) = moments(g)?;
            density(g)?;
            if velocity.iter().map(|v| v * v).sum::<f32>() * 3. > 0.15f32.powi(2) {
                return Err(Error::InvalidInput("pressure boundary initial Mach"));
            }
        }
        Ok(Self { domain, state })
    }
    /// True if the underlying compact state has been committed.
    pub fn is_committed(&self) -> bool {
        self.state.is_committed()
    }
    pub fn sparse(&self) -> &SparseState {
        &self.state
    }
    pub fn domain(&self) -> &PressureDomain {
        &self.domain
    }
    /// Read the transfer the next CPU streaming step will use. Pressure targets
    /// update ghosts after streaming and therefore cannot change this transfer.
    /// The preview is not a solver trial and cannot be committed.
    pub fn preview_next_transfer(&self, cancelled: impl Fn() -> bool) -> Result<TransferPreview> {
        if !self.is_committed() {
            return Err(Error::InvalidInput("pressure boundary staged state"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let domain = &self.domain.inner;
        let cfg = domain.base.config();
        let next = self
            .state
            .steps
            .checked_add(1)
            .ok_or(Error::ResourceLimit("pressure boundary steps"))?;
        let time = self.state.steps as f64 * cfg.timestep_s;
        let end = next as f64 * cfg.timestep_s;
        if !time.is_finite() || !end.is_finite() || end <= time {
            return Err(Error::Numerical("pressure boundary time cannot advance"));
        }
        let mut transfers = vec![0f64; domain.ports.len()];
        for k in 0..domain.base.fluid_cells() {
            if k & 4095 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            if domain.boundary_port[k].is_some() {
                continue;
            }
            for q in 0..Q {
                let source = domain.base.pull_sources()[k * Q + q] as usize;
                if let Some(port) = domain.boundary_port[source / Q] {
                    let incoming = f64::from(self.state.shifted[source]) + f64::from(WEIGHTS[q]);
                    let outgoing = f64::from(self.state.shifted[k * Q + OPPOSITE[q]])
                        + f64::from(WEIGHTS[OPPOSITE[q]]);
                    transfers[port] += incoming - outgoing;
                }
            }
        }
        let mut ports = Vec::with_capacity(domain.ports.len());
        for (i, &port_id) in domain.ports.iter().enumerate() {
            let outward_mass_kg = -transfers[i] * domain.mass_scale;
            let outward_nominal_m3_s = outward_mass_kg / cfg.density_kg_m3 / cfg.timestep_s;
            if !outward_mass_kg.is_finite() || !outward_nominal_m3_s.is_finite() {
                return Err(Error::Numerical("pressure boundary transfer"));
            }
            ports.push(PortTransfer {
                port_id,
                outward_mass_kg,
                outward_nominal_m3_s,
            });
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(TransferPreview {
            end_time_s: end,
            ports,
        })
    }
    /// Mass of interior fluid cells, excluding prescribed pressure nodes.
    pub fn interior_mass_kg(&self) -> Result<f64> {
        self.interior_mass(&self.state.shifted)
    }
    /// Maximum gauge-pressure mismatch at the declared cap locations. For
    /// experimental fractional caps, pressure is linearly interpolated between
    /// the adjacent interior node and ghost node. Every port must be supplied
    /// exactly once; this check does not establish boundary accuracy.
    pub fn boundary_pressure_residual_pa(
        &self,
        targets: &[PortPressure],
        cancelled: impl Fn() -> bool,
    ) -> Result<f64> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let topology = &self.domain.inner;
        if targets.len() != topology.ports.len() {
            return Err(Error::InvalidInput("pressure boundary residual targets"));
        }
        let mut expected = vec![None; topology.ports.len()];
        for target in targets {
            let id = topology
                .ports
                .binary_search(&target.port_id)
                .map_err(|_| Error::InvalidInput("pressure boundary residual port"))?;
            if !target.gauge_pa.is_finite() || expected[id].replace(target.gauge_pa).is_some() {
                return Err(Error::InvalidInput("pressure boundary residual value"));
            }
        }
        let mut residual = 0f64;
        for (i, node) in topology.nodes.iter().enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let ghost = density(&self.state.shifted[node.compact * Q..(node.compact + 1) * Q])?;
            let interior =
                density(&self.state.shifted[node.interior * Q..(node.interior + 1) * Q])?;
            let fraction = f64::from(node.cap_fraction);
            let pressure =
                ((1. - fraction) * interior + fraction * ghost - 1.) * topology.pressure_scale;
            let difference = (pressure - expected[node.port].expect("complete unique ports")).abs();
            if !difference.is_finite() {
                return Err(Error::Numerical("pressure boundary residual"));
            }
            residual = residual.max(difference);
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(residual)
    }
    fn interior_mass(&self, g: &[f32]) -> Result<f64> {
        let mut total = 0.;
        for (i, v) in g.chunks_exact(Q).enumerate() {
            if self.domain.inner.boundary_port[i].is_none() {
                total += density(v)?;
            }
        }
        let value = total * self.domain.inner.mass_scale;
        if !value.is_finite() || value <= 0. {
            return Err(Error::Numerical("pressure boundary interior mass"));
        }
        Ok(value)
    }
    /// Each schedule entry must provide every declared port exactly once.
    pub fn trial_cpu(
        &self,
        schedule: &[Vec<PortPressure>],
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial, Failure> {
        if !self.is_committed() {
            return Err(Failure::new(
                Error::InvalidInput("pressure boundary staged state"),
                0,
                None,
            ));
        }
        let count = schedule.len();
        let domain = &self.domain.inner;
        let cfg = domain.base.config();
        if count == 0
            || count > MAX_STEPS
            || domain
                .base
                .fluid_cells()
                .checked_mul(count)
                .is_none_or(|n| n > MAX_FLUID_UPDATES)
            || domain
                .ports
                .len()
                .checked_mul(count)
                .is_none_or(|n| n > 1_000_000)
        {
            return Err(Failure::new(
                Error::ResourceLimit("pressure boundary work"),
                0,
                None,
            ));
        }
        let end = self.state.steps.checked_add(count).ok_or_else(|| {
            Failure::new(Error::ResourceLimit("pressure boundary steps"), 0, None)
        })?;
        for i in self.state.steps..end {
            let t = i as f64 * cfg.timestep_s;
            let next = (i + 1) as f64 * cfg.timestep_s;
            if !t.is_finite() || !next.is_finite() || next <= t {
                return Err(Failure::new(
                    Error::Numerical("pressure boundary time cannot advance"),
                    0,
                    None,
                ));
            }
        }
        let mut targets = Vec::with_capacity(count);
        for (schedule_index, row) in schedule.iter().enumerate() {
            if schedule_index & 63 == 0 && cancelled() {
                return Err(Failure::new(Error::Cancelled, 0, None));
            }
            if row.len() != domain.ports.len() {
                return Err(Failure::new(
                    Error::InvalidInput("pressure boundary schedule length"),
                    0,
                    None,
                ));
            }
            let mut values = vec![None; domain.ports.len()];
            for p in row {
                let i = domain.ports.binary_search(&p.port_id).map_err(|_| {
                    Failure::new(
                        Error::InvalidInput("pressure boundary schedule port"),
                        0,
                        None,
                    )
                })?;
                let delta = p.gauge_pa / domain.pressure_scale;
                if !delta.is_finite()
                    || !(-0.1..=0.1).contains(&delta)
                    || values[i].replace(delta as f32).is_some()
                {
                    return Err(Failure::new(
                        Error::InvalidInput("pressure boundary schedule value"),
                        0,
                        None,
                    ));
                }
            }
            targets.push(
                values
                    .into_iter()
                    .map(|v| v.expect("unique complete ports"))
                    .collect::<Vec<_>>(),
            );
        }
        if cancelled() {
            return Err(Failure::new(Error::Cancelled, 0, None));
        }
        let initial = self
            .interior_mass(&self.state.shifted)
            .map_err(|e| Failure::new(e, 0, None))?;
        let mut old = self.state.shifted.clone();
        let mut next = vec![0f32; old.len()];
        let mut peak = 0f32;
        for (i, g) in old.chunks_exact(Q).enumerate() {
            let (_, u) = moments(g)
                .map_err(|e| Failure::new(e, 0, Some(domain.base.dense_indices()[i] as usize)))?;
            peak = peak.max(u.iter().map(|v| v * v).sum());
        }
        let mut exchanges = Vec::with_capacity(count);
        for (step, target) in targets.iter().enumerate() {
            if cancelled() {
                return Err(Failure::new(Error::Cancelled, step, None));
            }
            let mut transfers = vec![0f64; domain.ports.len()];
            let mut collision = 0f64;
            for k in 0..domain.base.fluid_cells() {
                if k & 4095 == 0 && cancelled() {
                    return Err(Failure::new(Error::Cancelled, step, None));
                }
                if domain.boundary_port[k].is_some() {
                    continue;
                }
                let mut g = [0f32; Q];
                for q in 0..Q {
                    let source = domain.base.pull_sources()[k * Q + q] as usize;
                    g[q] = old[source];
                    if let Some(port) = domain.boundary_port[source / Q] {
                        let incoming = f64::from(old[source]) + f64::from(WEIGHTS[q]);
                        let outgoing =
                            f64::from(old[k * Q + OPPOSITE[q]]) + f64::from(WEIGHTS[OPPOSITE[q]]);
                        transfers[port] += incoming - outgoing;
                    }
                }
                let dense = Some(domain.base.dense_indices()[k] as usize);
                let (d, u) = moments(&g).map_err(|e| Failure::new(e, step, dense))?;
                let mut sum = 0f32;
                let mut compensation = 0f32;
                for q in 0..Q {
                    let value = g[q] - domain.base.inner.omega * (g[q] - equilibrium(q, d, u));
                    next[k * Q + q] = value;
                    collision += f64::from(value) - f64::from(g[q]);
                    if self.state.mode == CollisionMode::RestMassCorrection {
                        let y = (value - g[q]) - compensation;
                        let t = sum + y;
                        compensation = (t - sum) - y;
                        sum = t;
                    }
                }
                if self.state.mode == CollisionMode::RestMassCorrection {
                    let before = next[k * Q];
                    next[k * Q] -= sum;
                    collision += f64::from(next[k * Q]) - f64::from(before);
                }
                let (_, u) =
                    moments(&next[k * Q..(k + 1) * Q]).map_err(|e| Failure::new(e, step, dense))?;
                peak = peak.max(u.iter().map(|v| v * v).sum());
            }
            for (index, node) in domain.nodes.iter().enumerate() {
                if index & 4095 == 0 && cancelled() {
                    return Err(Failure::new(Error::Cancelled, step, None));
                }
                let adjacent: [f32; Q] = next[node.interior * Q..(node.interior + 1) * Q]
                    .try_into()
                    .expect("interior slice");
                let dense = Some(domain.base.dense_indices()[node.compact] as usize);
                let (d, u) = moments(&adjacent).map_err(|e| Failure::new(e, step, dense))?;
                let ghost_target = if node.cap_fraction == 1. {
                    target[node.port]
                } else {
                    d + (target[node.port] - d) / node.cap_fraction
                };
                for (q, &v) in adjacent.iter().enumerate() {
                    next[node.compact * Q + q] =
                        equilibrium(q, ghost_target, u) + v - equilibrium(q, d, u);
                }
                let (_, u) = moments(&next[node.compact * Q..(node.compact + 1) * Q])
                    .map_err(|e| Failure::new(e, step, dense))?;
                peak = peak.max(u.iter().map(|v| v * v).sum());
            }
            let mut ports = Vec::with_capacity(domain.ports.len());
            for (i, &id) in domain.ports.iter().enumerate() {
                let outward = -transfers[i] * domain.mass_scale;
                let nominal = outward / cfg.density_kg_m3 / cfg.timestep_s;
                if !outward.is_finite() || !nominal.is_finite() {
                    return Err(Failure::new(
                        Error::Numerical("pressure boundary transfer"),
                        step,
                        None,
                    ));
                }
                ports.push(PortTransfer {
                    port_id: id,
                    outward_mass_kg: outward,
                    outward_nominal_m3_s: nominal,
                });
            }
            let mass = collision * domain.mass_scale;
            if !mass.is_finite() {
                return Err(Failure::new(
                    Error::Numerical("pressure boundary collision"),
                    step,
                    None,
                ));
            }
            exchanges.push(StepExchange {
                end_time_s: (self.state.steps + step + 1) as f64 * cfg.timestep_s,
                ports,
                collision_mass_change_kg: mass,
            });
            std::mem::swap(&mut old, &mut next);
        }
        if cancelled() {
            return Err(Failure::new(Error::Cancelled, count, None));
        }
        let final_mass = self
            .interior_mass(&old)
            .map_err(|e| Failure::new(e, count, None))?;
        let residual = final_mass - initial
            + exchanges
                .iter()
                .map(|s| {
                    s.ports.iter().map(|p| p.outward_mass_kg).sum::<f64>()
                        - s.collision_mass_change_kg
                })
                .sum::<f64>();
        if !residual.is_finite() {
            return Err(Failure::new(
                Error::Numerical("pressure boundary mass ledger"),
                count,
                None,
            ));
        }
        let mut state = SparseState::from_shifted(domain.base.clone(), old, end)
            .map_err(|e| Failure::new(e, count, None))?
            .with_collision_mode(self.state.mode);
        state.committed = false;
        Ok(Trial {
            state: Self {
                domain: self.domain.clone(),
                state,
            },
            diagnostics: Diagnostics {
                steps: count,
                initial_interior_mass_kg: initial,
                final_interior_mass_kg: final_mass,
                mass_balance_residual_kg: residual,
                maximum_mach: f64::from(peak).sqrt() * 3f64.sqrt(),
                exchanges,
            },
        })
    }
}
