//! Cellwise geometric fluxes and bounded passive-scalar transport on a moving mesh.
//!
//! Physical face fluxes are caller-supplied time integrals; no momentum,
//! pressure, FSI, or clinical solution is inferred.
use crate::conservative_flux::FluxTopology;
use hemo_core::{Error, Result};
use hemo_geom::moving_volume::MotionTrial;
use std::ptr;

#[derive(Debug, Clone, Copy)]
pub struct LedgerOptions {
    pub maximum_faces: usize,
    pub maximum_cells: usize,
    pub absolute_volume_tolerance_m3: f64,
    pub relative_volume_tolerance: f64,
}
impl Default for LedgerOptions {
    fn default() -> Self {
        Self {
            maximum_faces: 3_500_000,
            maximum_cells: 1_500_000,
            absolute_volume_tolerance_m3: 1e-15,
            relative_volume_tolerance: 1e-10,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct SweptFace {
    /// Same index and orientation as the source `FluxTopology`.
    pub face: usize,
    pub owner: usize,
    pub neighbour: Option<usize>,
    pub boundary_index: Option<usize>,
    /// Positive outward from the owner, into the neighbour when present.
    pub swept_volume_m3: f64,
    pub average_mesh_flux_m3_s: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct CellBalance {
    pub original_volume_m3: f64,
    pub endpoint_volume_m3: f64,
    pub outward_swept_volume_m3: f64,
    pub residual_m3: f64,
}

#[derive(Debug)]
pub struct MovingFluxLedger<'t, 'm> {
    topology: &'t FluxTopology<'m>,
    faces: Vec<SweptFace>,
    // Outward instantaneous mesh-volume rate multiplied by step duration,
    // sampled at normalized times 0, 1/2 and 1.
    mesh_rate_samples_m3: Vec<[f64; 3]>,
    cells: Vec<CellBalance>,
    duration_s: f64,
    max_boundary_difference_m3: f64,
}

#[derive(Clone, Copy, Default)]
struct Sum {
    value: f64,
    correction: f64,
}
impl Sum {
    fn add(&mut self, x: f64) {
        let y = x - self.correction;
        let t = self.value + y;
        self.correction = (t - self.value) - y;
        self.value = t;
    }
}
fn cancel(f: &impl Fn() -> bool) -> Result<()> {
    if f() { Err(Error::Cancelled) } else { Ok(()) }
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

impl<'t, 'm> MovingFluxLedger<'t, 'm> {
    pub fn build(
        topology: &'t FluxTopology<'m>,
        motion: &MotionTrial<'m>,
        options: LedgerOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        let mesh = topology.mesh();
        let endpoint = motion.endpoint();
        if !ptr::eq(mesh, motion.reference()) {
            return Err(Error::InvalidInput("moving flux reference mesh identity"));
        }
        if options.maximum_cells == 0
            || options.maximum_faces == 0
            || mesh.cells().len() > options.maximum_cells
            || topology.faces().len() > options.maximum_faces
        {
            return Err(Error::ResourceLimit("moving flux topology size"));
        }
        if !options.absolute_volume_tolerance_m3.is_finite()
            || options.absolute_volume_tolerance_m3 < 0.
            || !options.relative_volume_tolerance.is_finite()
            || !(0. ..=1e-3).contains(&options.relative_volume_tolerance)
            || !motion.duration_s().is_finite()
            || motion.duration_s() <= 0.
            || motion.faces.len() != mesh.boundary_faces().len()
        {
            return Err(Error::InvalidInput("moving flux options or motion"));
        }
        let mut sums = vec![Sum::default(); mesh.cells().len()];
        let mut faces = Vec::with_capacity(topology.faces().len());
        let mut mesh_rate_samples_m3 = Vec::with_capacity(topology.faces().len());
        let mut max_boundary: f64 = 0.;
        for (index, face) in topology.faces().iter().enumerate() {
            if index % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let mut ids = face.vertices.map(|i| i as usize);
            let point = |i: usize| {
                let p = mesh.vertices_m()[i];
                [p.x, p.y, p.z]
            };
            let orientation = dot(
                cross(
                    sub(point(ids[1]), point(ids[0])),
                    sub(point(ids[2]), point(ids[0])),
                ),
                face.outward_normal,
            );
            if !orientation.is_finite() || orientation == 0. {
                return Err(Error::Numerical("moving face orientation"));
            }
            if orientation < 0. {
                ids.swap(1, 2);
            }
            let p = ids.map(point);
            let d = ids.map(|i| {
                let q = endpoint.vertices_m()[i];
                sub([q.x, q.y, q.z], point(i))
            });
            let edge1 = sub(p[1], p[0]);
            let edge2 = sub(p[2], p[0]);
            let change1 = sub(d[1], d[0]);
            let change2 = sub(d[2], d[0]);
            let area = |s: f64| {
                cross(
                    std::array::from_fn(|j| edge1[j] + s * change1[j]),
                    std::array::from_fn(|j| edge2[j] + s * change2[j]),
                )
            };
            let (a, b, c) = (area(0.), area(0.5), area(1.));
            let integrated = std::array::from_fn(|j| (a[j] + 4. * b[j] + c[j]) / 12.);
            let mean = std::array::from_fn(|j| d[0][j] / 3. + d[1][j] / 3. + d[2][j] / 3.);
            let swept = dot(mean, integrated);
            let rate = swept / motion.duration_s();
            mesh_rate_samples_m3.push([dot(mean, a) / 2., dot(mean, b) / 2., dot(mean, c) / 2.]);
            if !swept.is_finite() || !rate.is_finite() {
                return Err(Error::Numerical("moving face flux overflow"));
            }
            let owner = face.owner as usize;
            let neighbour = face.neighbour.map(|n| n as usize);
            sums[owner].add(swept);
            if let Some(other) = neighbour {
                sums[other].add(-swept);
            }
            let boundary = face.boundary_index.map(|n| n as usize);
            if let Some(b) = boundary {
                let prior = motion.faces[b];
                if prior.boundary_face != b || !prior.swept_volume_m3.is_finite() {
                    return Err(Error::InvalidInput("moving boundary ledger identity"));
                }
                let error = (swept - prior.swept_volume_m3).abs();
                let v = mesh.cell_geometry()[owner]
                    .volume_m3()
                    .max(endpoint.cell_geometry()[owner].volume_m3());
                if error
                    > options.absolute_volume_tolerance_m3 + options.relative_volume_tolerance * v
                {
                    return Err(Error::Numerical("moving boundary ledger disagreement"));
                }
                max_boundary = max_boundary.max(error);
            }
            faces.push(SweptFace {
                face: index,
                owner,
                neighbour,
                boundary_index: boundary,
                swept_volume_m3: swept,
                average_mesh_flux_m3_s: rate,
            });
        }
        let mut cells = Vec::with_capacity(sums.len());
        for (i, sum) in sums.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let a = mesh.cell_geometry()[i].volume_m3();
            let b = endpoint.cell_geometry()[i].volume_m3();
            let residual = sum.value - (b - a);
            let tolerance =
                options.absolute_volume_tolerance_m3 + options.relative_volume_tolerance * a.max(b);
            if !residual.is_finite() || !tolerance.is_finite() || residual.abs() > tolerance {
                return Err(Error::Numerical("moving cell geometric conservation"));
            }
            cells.push(CellBalance {
                original_volume_m3: a,
                endpoint_volume_m3: b,
                outward_swept_volume_m3: sum.value,
                residual_m3: residual,
            });
        }
        cancel(&cancelled)?;
        Ok(Self {
            topology,
            faces,
            mesh_rate_samples_m3,
            cells,
            duration_s: motion.duration_s(),
            max_boundary_difference_m3: max_boundary,
        })
    }
    pub fn topology(&self) -> &'t FluxTopology<'m> {
        self.topology
    }
    pub fn faces(&self) -> &[SweptFace] {
        &self.faces
    }
    pub fn cells(&self) -> &[CellBalance] {
        &self.cells
    }
    pub fn duration_s(&self) -> f64 {
        self.duration_s
    }
    pub fn maximum_boundary_difference_m3(&self) -> f64 {
        self.max_boundary_difference_m3
    }
}

/// Range of instantaneous relative volume flux multiplied by step duration.
/// Signs follow the owner-outward orientation. Values are in m³ per step.
#[derive(Debug, Clone, Copy)]
pub struct RelativeFluxRange {
    pub face: usize,
    pub minimum_m3_per_step: f64,
    pub maximum_m3_per_step: f64,
}

/// Compute relative-flux extrema assuming each supplied physical face volume
/// is delivered at a constant rate during the linear mesh motion. The quadratic
/// extrema use floating-point arithmetic and are not exact sign certificates.
pub fn constant_physical_flux_ranges(
    ledger: &MovingFluxLedger<'_, '_>,
    physical_face_volume_m3: &[f64],
    cancelled: impl Fn() -> bool,
) -> Result<Vec<RelativeFluxRange>> {
    cancel(&cancelled)?;
    if physical_face_volume_m3.len() != ledger.faces.len()
        || physical_face_volume_m3.iter().any(|x| !x.is_finite())
    {
        return Err(Error::InvalidInput("constant physical face volumes"));
    }
    let mut result = Vec::with_capacity(ledger.faces.len());
    for (i, (&q, sample)) in physical_face_volume_m3
        .iter()
        .zip(&ledger.mesh_rate_samples_m3)
        .enumerate()
    {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        let [a, mid, end] = sample.map(|v| q - v);
        let quadratic = 2. * (a + end - 2. * mid);
        let linear = end - a - quadratic;
        if [a, mid, end, quadratic, linear]
            .iter()
            .any(|x| !x.is_finite())
        {
            return Err(Error::Numerical("constant flux range overflow"));
        }
        let mut minimum = a.min(end);
        let mut maximum = a.max(end);
        if quadratic != 0. {
            let stationary = -0.5 * (linear / quadratic);
            if stationary > 0. && stationary < 1. {
                let value = (quadratic * stationary + linear) * stationary + a;
                if !value.is_finite() {
                    return Err(Error::Numerical("constant flux extremum overflow"));
                }
                minimum = minimum.min(value);
                maximum = maximum.max(value);
            }
        }
        result.push(RelativeFluxRange {
            face: i,
            minimum_m3_per_step: minimum,
            maximum_m3_per_step: maximum,
        });
    }
    cancel(&cancelled)?;
    Ok(result)
}

/// Result of a scalar advance with the constant-physical-flux reversal check.
#[derive(Debug)]
pub struct ConstantFluxScalarStep {
    pub scalar: ScalarStep,
    pub relative_flux_ranges: Vec<RelativeFluxRange>,
}

/// Guard the one-upwind-sign scalar step against a computed intra-step reversal.
/// The caller must actually supply time-constant physical fluxes; a net
/// integrated flux alone cannot prove that assumption.
pub fn advance_scalar_constant_physical_flux(
    ledger: &MovingFluxLedger<'_, '_>,
    concentration: &[f64],
    physical_face_volume_m3: &[f64],
    boundary_inflow: &[Option<f64>],
    options: ScalarOptions,
    cancelled: impl Fn() -> bool,
) -> Result<ConstantFluxScalarStep> {
    let ranges = constant_physical_flux_ranges(ledger, physical_face_volume_m3, &cancelled)?;
    if ranges
        .iter()
        .any(|r| r.minimum_m3_per_step < 0. && r.maximum_m3_per_step > 0.)
    {
        return Err(Error::InvalidInput(
            "relative face flux reverses within step",
        ));
    }
    let scalar = advance_scalar(
        ledger,
        concentration,
        physical_face_volume_m3,
        boundary_inflow,
        options,
        cancelled,
    )?;
    Ok(ConstantFluxScalarStep {
        scalar,
        relative_flux_ranges: ranges,
    })
}

#[derive(Debug, Clone, Copy)]
pub struct ScalarOptions {
    /// Physical volume flux balance tolerance for each cell, in m³ per step.
    pub absolute_physical_balance_m3: f64,
    /// Multiplied by maximum absolute input face flux per step.
    pub relative_physical_balance: f64,
    /// Scalar amount balance tolerance; units depend on the scalar.
    pub absolute_amount_tolerance: f64,
    pub relative_amount_tolerance: f64,
}
impl Default for ScalarOptions {
    fn default() -> Self {
        Self {
            absolute_physical_balance_m3: 1e-15,
            relative_physical_balance: 1e-10,
            absolute_amount_tolerance: 1e-15,
            relative_amount_tolerance: 1e-10,
        }
    }
}

#[derive(Debug)]
pub struct ScalarStep {
    pub concentration: Vec<f64>,
    /// Net physical minus mesh-swept volume, positive outward from owner.
    pub relative_face_volume_m3: Vec<f64>,
    /// Positive scalar amount travels from owner to neighbour or exterior.
    pub signed_face_amount: Vec<f64>,
    pub old_total_amount: f64,
    pub new_total_amount: f64,
    pub boundary_outward_amount: f64,
    pub global_balance_error: f64,
    pub maximum_outgoing_cfl: f64,
    pub maximum_physical_balance_m3: f64,
    pub physical_balance_limit_m3: f64,
}

/// Advance a nonnegative cell scalar with prescribed integrated physical volume
/// fluxes and explicit boundary inflow concentrations, without mutating inputs.
/// Upwinding uses one net relative-flux sign per face for the entire step;
/// callers must resolve sign changes within the step separately.
pub fn advance_scalar(
    ledger: &MovingFluxLedger<'_, '_>,
    concentration: &[f64],
    physical_face_volume_m3: &[f64],
    boundary_inflow: &[Option<f64>],
    options: ScalarOptions,
    cancelled: impl Fn() -> bool,
) -> Result<ScalarStep> {
    cancel(&cancelled)?;
    let n = ledger.cells.len();
    let nf = ledger.faces.len();
    if concentration.len() != n
        || physical_face_volume_m3.len() != nf
        || boundary_inflow.len() != ledger.topology.mesh().boundary_faces().len()
        || concentration.iter().any(|x| !x.is_finite() || *x < 0.)
        || physical_face_volume_m3.iter().any(|x| !x.is_finite())
        || boundary_inflow
            .iter()
            .flatten()
            .any(|x| !x.is_finite() || *x < 0.)
        || !options.absolute_physical_balance_m3.is_finite()
        || options.absolute_physical_balance_m3 < 0.
        || !options.relative_physical_balance.is_finite()
        || !(0. ..=1e-3).contains(&options.relative_physical_balance)
        || !options.absolute_amount_tolerance.is_finite()
        || options.absolute_amount_tolerance < 0.
        || !options.relative_amount_tolerance.is_finite()
        || !(0. ..=1e-3).contains(&options.relative_amount_tolerance)
    {
        return Err(Error::InvalidInput("moving scalar inputs or tolerance"));
    }
    let mut balance = vec![Sum::default(); n];
    let mut outgoing = vec![Sum::default(); n];
    let mut relative = Vec::with_capacity(nf);
    let mut max_physical: f64 = 0.;
    for (i, (face, &q)) in ledger.faces.iter().zip(physical_face_volume_m3).enumerate() {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        let r = q - face.swept_volume_m3;
        if !r.is_finite() {
            return Err(Error::Numerical("relative volume flux overflow"));
        }
        max_physical = max_physical.max(q.abs());
        balance[face.owner].add(q);
        if let Some(other) = face.neighbour {
            balance[other].add(-q);
            if r < 0. {
                outgoing[other].add(-r);
            }
        }
        if r > 0. {
            outgoing[face.owner].add(r);
        }
        relative.push(r);
    }
    let balance_limit =
        options.absolute_physical_balance_m3 + options.relative_physical_balance * max_physical;
    if !balance_limit.is_finite() {
        return Err(Error::Numerical("physical balance tolerance overflow"));
    }
    let mut max_cfl: f64 = 0.;
    let mut max_balance: f64 = 0.;
    let mut amounts = vec![Sum::default(); n];
    let mut old_total = Sum::default();
    for i in 0..n {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        let vol = ledger.cells[i].original_volume_m3;
        if !balance[i].value.is_finite() || balance[i].value.abs() > balance_limit {
            return Err(Error::InvalidInput(
                "physical face flux is not cellwise conservative",
            ));
        }
        max_balance = max_balance.max(balance[i].value.abs());
        if !outgoing[i].value.is_finite() || outgoing[i].value > vol {
            return Err(Error::InvalidInput(
                "moving scalar outgoing CFL exceeds one",
            ));
        }
        max_cfl = max_cfl.max(outgoing[i].value / vol);
        let initial = concentration[i] * vol;
        if !initial.is_finite() {
            return Err(Error::Numerical("scalar amount overflow"));
        }
        amounts[i].add(initial);
        old_total.add(initial);
    }
    let mut signed = Vec::with_capacity(nf);
    let mut boundary = Sum::default();
    for (i, (face, &q)) in ledger.faces.iter().zip(&relative).enumerate() {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        let upstream = if q >= 0. {
            concentration[face.owner]
        } else if let Some(other) = face.neighbour {
            concentration[other]
        } else {
            boundary_inflow[face
                .boundary_index
                .ok_or(Error::Numerical("missing boundary identity"))?]
            .ok_or(Error::InvalidInput("missing scalar boundary inflow"))?
        };
        let mass = q * upstream;
        if !mass.is_finite() {
            return Err(Error::Numerical("scalar face transfer overflow"));
        }
        amounts[face.owner].add(-mass);
        if let Some(other) = face.neighbour {
            amounts[other].add(mass);
        } else {
            boundary.add(mass);
        }
        signed.push(mass);
    }
    let mut result = Vec::with_capacity(n);
    let mut new_total = Sum::default();
    for (i, amount) in amounts.iter().enumerate() {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        if !amount.value.is_finite() || amount.value < 0. {
            return Err(Error::Numerical("invalid scalar updated amount"));
        }
        let value = amount.value / ledger.cells[i].endpoint_volume_m3;
        if !value.is_finite() {
            return Err(Error::Numerical("scalar concentration overflow"));
        }
        result.push(value);
        new_total.add(amount.value);
    }
    let error = new_total.value - old_total.value + boundary.value;
    let tolerance = options.absolute_amount_tolerance
        + options.relative_amount_tolerance
            * old_total
                .value
                .max(new_total.value)
                .max(boundary.value.abs());
    if !error.is_finite() || !tolerance.is_finite() || error.abs() > tolerance {
        return Err(Error::Numerical("moving scalar global conservation"));
    }
    cancel(&cancelled)?;
    Ok(ScalarStep {
        concentration: result,
        relative_face_volume_m3: relative,
        signed_face_amount: signed,
        old_total_amount: old_total.value,
        new_total_amount: new_total.value,
        boundary_outward_amount: boundary.value,
        global_balance_error: error,
        maximum_outgoing_cfl: max_cfl,
        maximum_physical_balance_m3: max_balance,
        physical_balance_limit_m3: balance_limit,
    })
}

/// Bounds for integrating the sign-separated quadratic relative face flux.
#[derive(Debug, Clone, Copy)]
pub struct GrossFluxOptions {
    pub absolute_volume_tolerance_m3: f64,
    pub relative_volume_tolerance: f64,
    pub maximum_bisection_iterations: usize,
    pub maximum_root_evaluations: usize,
}
impl Default for GrossFluxOptions {
    fn default() -> Self {
        Self {
            absolute_volume_tolerance_m3: 1e-15,
            relative_volume_tolerance: 1e-10,
            maximum_bisection_iterations: 64,
            maximum_root_evaluations: 20_000_000,
        }
    }
}

/// Gross owner-outward and owner-inward volumes for one face over a step.
#[derive(Debug, Clone, Copy)]
pub struct GrossRelativeVolume {
    pub face: usize,
    pub outward_m3: f64,
    pub inward_m3: f64,
    pub sign_crossings: usize,
    /// Root-bracket estimate; this does not include floating-point roundoff.
    pub root_uncertainty_m3: f64,
    pub net_disagreement_m3: f64,
}

fn gross_polynomial(
    samples: [f64; 3],
    net: f64,
    options: GrossFluxOptions,
    root_evaluations: &mut usize,
    cancelled: &impl Fn() -> bool,
) -> Result<(f64, f64, usize, f64, f64)> {
    let [a, middle, end] = samples;
    let c = 2. * ((end - middle) - (middle - a));
    let b = end - a - c;
    if [a, b, c, middle, end, net].iter().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("gross relative flux polynomial overflow"));
    }
    let eval = |x: f64| (c * x + b) * x + a;
    let mut monotonic = vec![0.];
    if c != 0. {
        let t = -0.5 * (b / c);
        if t > 0. && t < 1. {
            monotonic.push(t);
        }
    }
    monotonic.push(1.);
    let mut cuts = vec![0.];
    let mut crossings = 0;
    let mut uncertainty = 0.;
    for window in monotonic.windows(2) {
        let (mut lo, mut hi) = (window[0], window[1]);
        let (mut flo, mut fhi) = (eval(lo), eval(hi));
        if !flo.is_finite() || !fhi.is_finite() {
            return Err(Error::Numerical("gross relative flux evaluation overflow"));
        }
        if (flo < 0. && fhi > 0.) || (flo > 0. && fhi < 0.) {
            crossings += 1;
            for iteration in 0..options.maximum_bisection_iterations {
                if iteration % 32 == 0 {
                    cancel(cancelled)?;
                }
                *root_evaluations = root_evaluations
                    .checked_add(1)
                    .ok_or(Error::ResourceLimit("gross flux root work"))?;
                if *root_evaluations > options.maximum_root_evaluations {
                    return Err(Error::ResourceLimit("gross flux root work"));
                }
                let mid = lo + (hi - lo) * 0.5;
                if mid == lo || mid == hi {
                    break;
                }
                let fm = eval(mid);
                if !fm.is_finite() {
                    return Err(Error::Numerical("gross flux root overflow"));
                }
                if fm == 0. {
                    lo = mid;
                    hi = mid;
                    flo = 0.;
                    fhi = 0.;
                    break;
                }
                if (flo < 0. && fm < 0.) || (flo > 0. && fm > 0.) {
                    lo = mid;
                    flo = fm;
                } else {
                    hi = mid;
                    fhi = fm;
                }
            }
            let root = lo + (hi - lo) * 0.5;
            let bound = (hi - lo) * flo.abs().max(fhi.abs());
            uncertainty += bound;
            if !root.is_finite() || !uncertainty.is_finite() {
                return Err(Error::Numerical("gross flux root uncertainty overflow"));
            }
            cuts.push(root);
        }
    }
    cuts.push(1.);
    let mut outward = Sum::default();
    let mut inward = Sum::default();
    for window in cuts.windows(2) {
        let (lo, hi) = (window[0], window[1]);
        let mid = lo + (hi - lo) * 0.5;
        // Simpson's rule is exact for the quadratic in real arithmetic.
        let area = (hi - lo) / 6. * (eval(lo) + 4. * eval(mid) + eval(hi));
        let mut sign = eval(mid);
        if sign == 0. {
            let left = eval(lo);
            let right = eval(hi);
            sign = if left.abs() >= right.abs() {
                left
            } else {
                right
            };
        }
        if !area.is_finite() || !sign.is_finite() {
            return Err(Error::Numerical("gross flux integration overflow"));
        }
        if sign > 0. {
            if area < 0. {
                return Err(Error::Numerical("gross flux positive interval"));
            }
            outward.add(area);
        } else if sign < 0. {
            if area > 0. {
                return Err(Error::Numerical("gross flux negative interval"));
            }
            inward.add(-area);
        } else if area != 0. {
            return Err(Error::Numerical("gross flux ambiguous interval"));
        }
    }
    let difference = (outward.value - inward.value - net).abs();
    let scale = outward.value.max(inward.value).max(net.abs());
    let tolerance =
        options.absolute_volume_tolerance_m3 + options.relative_volume_tolerance * scale;
    if !tolerance.is_finite()
        || !difference.is_finite()
        || uncertainty > tolerance
        || difference > tolerance
    {
        return Err(Error::Numerical("gross flux accuracy tolerance"));
    }
    Ok((
        outward.value,
        inward.value,
        crossings,
        uncertainty,
        difference,
    ))
}

/// Integrate each signed relative face flux under the constant physical rate
/// assumption. The bisection estimate does not certify floating-point signs.
pub fn integrate_constant_physical_flux(
    ledger: &MovingFluxLedger<'_, '_>,
    physical_face_volume_m3: &[f64],
    options: GrossFluxOptions,
    cancelled: impl Fn() -> bool,
) -> Result<Vec<GrossRelativeVolume>> {
    cancel(&cancelled)?;
    if physical_face_volume_m3.len() != ledger.faces.len()
        || physical_face_volume_m3.iter().any(|x| !x.is_finite())
        || !options.absolute_volume_tolerance_m3.is_finite()
        || options.absolute_volume_tolerance_m3 < 0.
        || !options.relative_volume_tolerance.is_finite()
        || !(0. ..=1e-3).contains(&options.relative_volume_tolerance)
        || !(1..=128).contains(&options.maximum_bisection_iterations)
        || !(1..=100_000_000).contains(&options.maximum_root_evaluations)
    {
        return Err(Error::InvalidInput("gross relative flux inputs or limits"));
    }
    let mut roots = 0;
    let mut output = Vec::with_capacity(ledger.faces.len());
    for (i, ((face, samples), &q)) in ledger
        .faces
        .iter()
        .zip(&ledger.mesh_rate_samples_m3)
        .zip(physical_face_volume_m3)
        .enumerate()
    {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        let values = samples.map(|v| q - v);
        let (outward, inward, crossings, uncertainty, difference) = gross_polynomial(
            values,
            q - face.swept_volume_m3,
            options,
            &mut roots,
            &cancelled,
        )?;
        output.push(GrossRelativeVolume {
            face: i,
            outward_m3: outward,
            inward_m3: inward,
            sign_crossings: crossings,
            root_uncertainty_m3: uncertainty,
            net_disagreement_m3: difference,
        });
    }
    cancel(&cancelled)?;
    Ok(output)
}

/// First-order scalar result and gross relative face volumes.
#[derive(Debug)]
pub struct GrossFluxScalarStep {
    pub scalar: ScalarStep,
    pub gross_relative_volumes: Vec<GrossRelativeVolume>,
}

/// Advance using old concentrations for both directions over the complete step.
/// This is first-order in time and assumes constant physical face fluxes.
pub fn advance_scalar_with_gross_constant_flux(
    ledger: &MovingFluxLedger<'_, '_>,
    concentration: &[f64],
    physical_face_volume_m3: &[f64],
    boundary_inflow: &[Option<f64>],
    scalar_options: ScalarOptions,
    flux_options: GrossFluxOptions,
    cancelled: impl Fn() -> bool,
) -> Result<GrossFluxScalarStep> {
    // Reuse all existing input, physical-balance and net-step checks.
    let mut scalar = advance_scalar(
        ledger,
        concentration,
        physical_face_volume_m3,
        boundary_inflow,
        scalar_options,
        &cancelled,
    )?;
    let gross = integrate_constant_physical_flux(
        ledger,
        physical_face_volume_m3,
        flux_options,
        &cancelled,
    )?;
    let n = ledger.cells.len();
    let mut outgoing = vec![Sum::default(); n];
    for (i, (face, volume)) in ledger.faces.iter().zip(&gross).enumerate() {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        outgoing[face.owner].add(volume.outward_m3);
        if let Some(other) = face.neighbour {
            outgoing[other].add(volume.inward_m3);
        }
    }
    let mut maximum_cfl: f64 = 0.;
    let mut amounts = vec![Sum::default(); n];
    for (i, cell) in ledger.cells.iter().enumerate() {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        if !outgoing[i].value.is_finite() || outgoing[i].value > cell.original_volume_m3 {
            return Err(Error::InvalidInput(
                "gross moving scalar outgoing CFL exceeds one",
            ));
        }
        maximum_cfl = maximum_cfl.max(outgoing[i].value / cell.original_volume_m3);
        amounts[i].add(concentration[i] * cell.original_volume_m3);
    }
    let mut boundary = Sum::default();
    let mut signed = Vec::with_capacity(gross.len());
    for (i, (face, volume)) in ledger.faces.iter().zip(&gross).enumerate() {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        let incoming = if volume.inward_m3 == 0. {
            0.
        } else if let Some(other) = face.neighbour {
            concentration[other]
        } else {
            boundary_inflow[face
                .boundary_index
                .ok_or(Error::Numerical("missing boundary identity"))?]
            .ok_or(Error::InvalidInput("missing scalar boundary inflow"))?
        };
        let transfer = volume.outward_m3 * concentration[face.owner] - volume.inward_m3 * incoming;
        if !transfer.is_finite() {
            return Err(Error::Numerical("gross scalar face transfer overflow"));
        }
        amounts[face.owner].add(-transfer);
        if let Some(other) = face.neighbour {
            amounts[other].add(transfer);
        } else {
            boundary.add(transfer);
        }
        signed.push(transfer);
    }
    let mut values = Vec::with_capacity(n);
    let mut total = Sum::default();
    for (i, amount) in amounts.iter().enumerate() {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        if !amount.value.is_finite() || amount.value < 0. {
            return Err(Error::Numerical("invalid gross scalar amount"));
        }
        let value = amount.value / ledger.cells[i].endpoint_volume_m3;
        if !value.is_finite() {
            return Err(Error::Numerical("gross scalar concentration overflow"));
        }
        values.push(value);
        total.add(amount.value);
    }
    let error = total.value - scalar.old_total_amount + boundary.value;
    let tolerance = scalar_options.absolute_amount_tolerance
        + scalar_options.relative_amount_tolerance
            * scalar
                .old_total_amount
                .max(total.value)
                .max(boundary.value.abs());
    if !error.is_finite() || !tolerance.is_finite() || error.abs() > tolerance {
        return Err(Error::Numerical("gross scalar global conservation"));
    }
    cancel(&cancelled)?;
    scalar.concentration = values;
    scalar.signed_face_amount = signed;
    scalar.new_total_amount = total.value;
    scalar.boundary_outward_amount = boundary.value;
    scalar.global_balance_error = error;
    scalar.maximum_outgoing_cfl = maximum_cfl;
    Ok(GrossFluxScalarStep {
        scalar,
        gross_relative_volumes: gross,
    })
}

#[cfg(test)]
mod gross_tests {
    use super::*;
    fn check(samples: [f64; 3], net: f64, expected: (f64, f64, usize)) {
        let mut work = 0;
        let (a, b, n, _, err) = gross_polynomial(
            samples,
            net,
            GrossFluxOptions::default(),
            &mut work,
            &|| false,
        )
        .unwrap();
        assert!((a - expected.0).abs() < 1e-14);
        assert!((b - expected.1).abs() < 1e-14);
        assert_eq!(n, expected.2);
        assert!(err < 1e-14);
    }
    #[test]
    fn analytical_constant_linear_tangent_and_two_roots() {
        check([0., 0., 0.], 0., (0., 0., 0));
        check([2., 2., 2.], 2., (2., 0., 0));
        check([-0.5, 0., 0.5], 0., (0.125, 0.125, 1));
        check([0.25, 0., 0.25], 1. / 12., (1. / 12., 0., 0));
        check(
            [3. / 16., -1. / 16., 3. / 16.],
            1. / 48.,
            (1. / 24., 1. / 48., 2),
        );
    }
    #[test]
    fn root_budget_and_cancellation_are_enforced() {
        let mut work = 0;
        let options = GrossFluxOptions {
            maximum_root_evaluations: 1,
            ..GrossFluxOptions::default()
        };
        assert!(matches!(
            gross_polynomial([-0.2, 0.3, 0.8], 0.3, options, &mut work, &|| false),
            Err(Error::ResourceLimit(_))
        ));
        let mut work = 0;
        assert!(matches!(
            gross_polynomial(
                [-0.2, 0.3, 0.8],
                0.3,
                GrossFluxOptions::default(),
                &mut work,
                &|| true
            ),
            Err(Error::Cancelled)
        ));
    }
}
