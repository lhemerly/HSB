//! Conservative RT0 reconstruction from tetrahedral face volume flows.
//!
//! This is a kinematic field, not a momentum or pressure solve. Even when
//! balanced, its tangential trace may jump across faces and it does not enforce
//! no-slip or supply wall shear stress.
use crate::{
    Sum,
    conservative_flux::{ConservativeFlux, FluxTopology},
};
use hemo_core::{Error, Result};

#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub maximum_cells: usize,
    pub maximum_faces: usize,
    /// Accepted cell imbalance is at most absolute + relative * maximum |face flow|.
    pub absolute_balance_tolerance_m3_s: f64,
    pub relative_balance_tolerance: f64,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            maximum_cells: 1_500_000,
            maximum_faces: 3_500_000,
            absolute_balance_tolerance_m3_s: 1e-15,
            relative_balance_tolerance: 1e-10,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Diagnostics {
    pub balance_tolerance_m3_s: f64,
    pub maximum_absolute_cell_balance_m3_s: f64,
    pub maximum_absolute_divergence_per_second: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct CellField {
    /// Outward flow on the face opposite each vertex in the cell's input order.
    pub outward_face_flows_m3_s: [f64; 4],
    pub divergence_per_second: f64,
}

/// Borrows the exact topology and mesh. Flow data is copied on construction.
#[derive(Debug)]
pub struct RtFaceVelocity<'t, 'm> {
    topology: &'t FluxTopology<'m>,
    cells: Vec<CellField>,
    diagnostics: Diagnostics,
}
impl<'t, 'm> RtFaceVelocity<'t, 'm> {
    pub fn from_projection(
        projection: &ConservativeFlux<'t, 'm>,
        options: Options,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        Self::new(
            projection.topology(),
            projection.face_flows_m3_s(),
            options,
            cancelled,
        )
    }

    /// Flows are in topology face order, positive out of owner and into neighbour.
    pub fn new(
        topology: &'t FluxTopology<'m>,
        flows_m3_s: &[f64],
        options: Options,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let mesh = topology.mesh();
        if options.maximum_cells == 0
            || options.maximum_faces == 0
            || !options.absolute_balance_tolerance_m3_s.is_finite()
            || options.absolute_balance_tolerance_m3_s < 0.
            || !options.relative_balance_tolerance.is_finite()
            || options.relative_balance_tolerance < 0.
        {
            return Err(Error::InvalidInput("RT0 limits or balance tolerance"));
        }
        if mesh.cells().len() > options.maximum_cells
            || topology.faces().len() > options.maximum_faces
        {
            return Err(Error::ResourceLimit("RT0 mesh size"));
        }
        if flows_m3_s.len() != topology.faces().len() || flows_m3_s.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput("RT0 face flows"));
        }
        let max_flow = flows_m3_s.iter().fold(0f64, |a, q| a.max(q.abs()));
        let tolerance =
            options.absolute_balance_tolerance_m3_s + options.relative_balance_tolerance * max_flow;
        if !tolerance.is_finite() {
            return Err(Error::Numerical("RT0 balance tolerance overflow"));
        }
        let mut cells = vec![
            CellField {
                outward_face_flows_m3_s: [0.; 4],
                divergence_per_second: 0.
            };
            mesh.cells().len()
        ];
        let mut assigned = vec![0u8; cells.len()];
        for (i, (face, &flow)) in topology.faces().iter().zip(flows_m3_s).enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            for (cell, q) in [(Some(face.owner), flow), (face.neighbour, -flow)] {
                let Some(cell) = cell else {
                    continue;
                };
                let idx = cell as usize;
                let ids = mesh
                    .cells()
                    .get(idx)
                    .ok_or(Error::Numerical("RT0 face owner"))?;
                let opposite = ids
                    .iter()
                    .position(|v| !face.vertices.contains(v))
                    .ok_or(Error::Numerical("RT0 face incidence"))?;
                if assigned[idx] & (1 << opposite) != 0 {
                    return Err(Error::Numerical("RT0 duplicate cell face"));
                }
                assigned[idx] |= 1 << opposite;
                cells[idx].outward_face_flows_m3_s[opposite] = q;
            }
        }
        let mut max_balance = 0f64;
        let mut max_divergence = 0f64;
        for (i, cell) in cells.iter_mut().enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            if assigned[i] != 0b1111 {
                return Err(Error::Numerical("RT0 missing cell face"));
            }
            let mut sum = Sum::default();
            for q in cell.outward_face_flows_m3_s {
                sum.add(q);
            }
            let balance = sum.value();
            if !balance.is_finite() {
                return Err(Error::Numerical("RT0 cell balance overflow"));
            }
            if balance.abs() > tolerance {
                return Err(Error::InvalidInput("RT0 cell balance exceeds tolerance"));
            }
            cell.divergence_per_second = balance / mesh.cell_geometry()[i].volume_m3();
            if !cell.divergence_per_second.is_finite() {
                return Err(Error::Numerical("RT0 divergence overflow"));
            }
            max_balance = max_balance.max(balance.abs());
            max_divergence = max_divergence.max(cell.divergence_per_second.abs());
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Self {
            topology,
            cells,
            diagnostics: Diagnostics {
                balance_tolerance_m3_s: tolerance,
                maximum_absolute_cell_balance_m3_s: max_balance,
                maximum_absolute_divergence_per_second: max_divergence,
            },
        })
    }
    pub fn topology(&self) -> &'t FluxTopology<'m> {
        self.topology
    }
    pub fn cells(&self) -> &[CellField] {
        &self.cells
    }
    pub fn diagnostics(&self) -> Diagnostics {
        self.diagnostics
    }

    /// Sample inside a specified cell using barycentric weights in its original
    /// vertex order. The four finite nonnegative weights must sum to 1 within
    /// 1e-12; they are normalized by their sum before evaluation.
    pub fn velocity_at_barycentric(&self, cell: usize, barycentric: [f64; 4]) -> Result<[f64; 3]> {
        let Some(field) = self.cells.get(cell) else {
            return Err(Error::InvalidInput("RT0 cell index"));
        };
        if barycentric
            .iter()
            .any(|v| !v.is_finite() || *v < 0. || *v > 1.)
        {
            return Err(Error::InvalidInput("RT0 barycentric weights"));
        }
        let total: f64 = barycentric.iter().sum();
        if !total.is_finite() || (total - 1.).abs() > 1e-12 {
            return Err(Error::InvalidInput("RT0 barycentric sum"));
        }
        let weights = barycentric.map(|x| x / total);
        let mesh = self.topology.mesh();
        let points = mesh.cells()[cell].map(|i| mesh.vertices_m()[i as usize]);
        let denominator = 3. * mesh.cell_geometry()[cell].volume_m3();
        if !denominator.is_finite() || denominator <= 0. {
            return Err(Error::Numerical("RT0 volume range"));
        }
        let mut result = [0.; 3];
        for (axis, component) in result.iter_mut().enumerate() {
            let mut sum = Sum::default();
            for i in 0..4 {
                let mut delta = Sum::default();
                for j in 0..4 {
                    delta.add(weights[j] * (points[j][axis] - points[i][axis]));
                }
                sum.add((field.outward_face_flows_m3_s[i] / denominator) * delta.value());
            }
            *component = sum.value();
        }
        if result.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("RT0 velocity overflow"));
        }
        Ok(result)
    }
}
