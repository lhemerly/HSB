//! Weighted least-change correction of oriented tetrahedral face flows.
//!
//! This is a kinematic conservation projection, not a momentum solve. Its dual
//! potential is not pressure. It does not modify supplied nodal velocity, enforce
//! tangential no-slip, or supply a differentiable field for wall shear stress.
use crate::{Sum, dot};
use hemo_core::uom::si::volume_rate::cubic_meter_per_second;
use hemo_core::{Error, Result, Velocity, VolumeRate};
use hemo_geom::volume::TetrahedralMesh;

#[derive(Debug, Clone, Copy)]
pub struct FluxTopologyLimits {
    pub maximum_cells: usize,
    pub maximum_faces: usize,
    pub maximum_face_records: usize,
}
impl Default for FluxTopologyLimits {
    fn default() -> Self {
        Self {
            maximum_cells: 1_500_000,
            maximum_faces: 3_500_000,
            maximum_face_records: 6_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ProjectionOptions {
    pub maximum_iterations: usize,
    /// Includes face traversals during initial integration, matrix products,
    /// residual replacement, preconditioner coefficient traversals and final
    /// validation. Not a CPU-time bound.
    pub maximum_face_visits: usize,
    /// Acceptance: abs(balance of each cell) <= absolute + relative * max|q0|.
    /// q0 includes explicit boundary prescriptions, before correction.
    pub absolute_balance_tolerance: VolumeRate,
    pub relative_balance_tolerance: f64,
}
impl Default for ProjectionOptions {
    fn default() -> Self {
        Self {
            maximum_iterations: 10_000,
            maximum_face_visits: 10_000_000_000,
            absolute_balance_tolerance: VolumeRate::new::<cubic_meter_per_second>(1e-15),
            relative_balance_tolerance: 1e-10,
        }
    }
}

/// One entry per mesh boundary face, in its unchanged canonical order.
#[derive(Debug, Clone, Copy)]
pub enum BoundaryFlux {
    /// Preserved exactly, including its sign. Walls normally prescribe zero.
    Prescribed(VolumeRate),
    /// Allows the projection to change the supplied face flow. This does not
    /// impose outlet pressure, impedance, a flow split, or prevent backflow.
    Correctable,
}

/// Globally unique face; positive flux leaves owner and enters neighbour.
/// Faces and their vertices are lexicographically ordered, independently of
/// input tetrahedron winding. Owner is the lower original cell index.
#[derive(Debug, Clone, Copy)]
pub struct FluxFace {
    pub vertices: [u32; 3],
    pub owner: u32,
    pub neighbour: Option<u32>,
    pub boundary_index: Option<u32>,
    pub outward_normal: [f64; 3],
    pub area_m2: f64,
    /// area / sum of adjacent centroid-to-face normal distances (metres).
    /// This is a geometric projection weight, not hydraulic conductance.
    pub weight_m: f64,
}

#[derive(Debug)]
pub struct FluxTopology<'a> {
    mesh: &'a TetrahedralMesh,
    faces: Vec<FluxFace>,
    components: Vec<usize>,
    roots: Vec<usize>,
}

#[derive(Debug, Clone, Copy)]
pub struct ProjectionDiagnostics {
    pub iterations: usize,
    pub face_visits: usize,
    pub components: usize,
    pub closed_components: usize,
    pub balance_tolerance_m3_s: f64,
    pub maximum_initial_cell_balance_m3_s: f64,
    pub maximum_final_cell_balance_m3_s: f64,
    pub maximum_free_face_correction_m3_s: f64,
    pub maximum_prescribed_boundary_change_m3_s: f64,
    /// sum((q-q0)^2 / weight), over correctable faces only, in m^5/s^2.
    pub weighted_correction_squared_m5_s2: f64,
}

#[derive(Debug)]
pub struct ConservativeFlux<'t, 'm> {
    topology: &'t FluxTopology<'m>,
    initial: Vec<f64>,
    corrected: Vec<f64>,
    balance: Vec<f64>,
    potential: Vec<f64>,
    diagnostics: ProjectionDiagnostics,
}
impl<'t, 'm> ConservativeFlux<'t, 'm> {
    pub fn topology(&self) -> &'t FluxTopology<'m> {
        self.topology
    }
    /// Face flows after prescribed boundary replacement, before projection.
    pub fn initial_face_flows_m3_s(&self) -> &[f64] {
        &self.initial
    }
    pub fn face_flows_m3_s(&self) -> &[f64] {
        &self.corrected
    }
    pub fn cell_balances_m3_s(&self) -> &[f64] {
        &self.balance
    }
    /// Least-change Lagrange multiplier; never a physical pressure prediction.
    pub fn correction_potential_m2_s(&self) -> &[f64] {
        &self.potential
    }
    pub fn diagnostics(&self) -> ProjectionDiagnostics {
        self.diagnostics
    }
    pub fn boundary_flows(&self) -> Vec<VolumeRate> {
        let mut values = vec![
            VolumeRate::new::<cubic_meter_per_second>(0.);
            self.topology.mesh.boundary_faces().len()
        ];
        for (f, &q) in self.topology.faces.iter().zip(&self.corrected) {
            if let Some(i) = f.boundary_index {
                values[i as usize] = VolumeRate::new::<cubic_meter_per_second>(q);
            }
        }
        values
    }
}

#[derive(Clone, Copy)]
struct Record {
    vertices: [u32; 3],
    cell: u32,
    opposite: u32,
}

fn check(cancelled: &(impl Fn() -> bool + ?Sized)) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}
fn root(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}
fn peak(v: &[f64]) -> f64 {
    v.iter().map(|x| x.abs()).fold(0., f64::max)
}
fn finite(v: &[f64]) -> Result<()> {
    if v.iter().any(|x| !x.is_finite()) {
        Err(Error::Numerical("flux projection overflow"))
    } else {
        Ok(())
    }
}
fn inner(a: &[f64], b: &[f64]) -> Result<f64> {
    let mut s = Sum::default();
    for (&x, &y) in a.iter().zip(b) {
        s.add(x * y);
    }
    let v = s.value();
    if v.is_finite() {
        Ok(v)
    } else {
        Err(Error::Numerical("flux projection inner product"))
    }
}

impl<'m> FluxTopology<'m> {
    pub fn new(
        mesh: &'m TetrahedralMesh,
        limits: FluxTopologyLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        check(&cancelled)?;
        let n = mesh.cells().len();
        if limits.maximum_cells == 0
            || limits.maximum_faces == 0
            || limits.maximum_face_records == 0
        {
            return Err(Error::InvalidInput("flux topology limits"));
        }
        if n > limits.maximum_cells
            || n.checked_mul(4)
                .is_none_or(|v| v > limits.maximum_face_records)
        {
            return Err(Error::ResourceLimit("flux topology size"));
        }
        let mut records = Vec::with_capacity(4 * n);
        for (i, ids) in mesh.cells().iter().enumerate() {
            if i % 4096 == 0 {
                check(&cancelled)?;
            }
            for opposite in 0..4 {
                let mut vertices = [0; 3];
                let mut k = 0;
                for (j, &id) in ids.iter().enumerate() {
                    if j != opposite {
                        vertices[k] = id;
                        k += 1;
                    }
                }
                vertices.sort_unstable();
                records.push(Record {
                    vertices,
                    cell: i as u32,
                    opposite: ids[opposite],
                });
            }
        }
        records.sort_unstable_by_key(|r| (r.vertices, r.cell));
        check(&cancelled)?;
        let face_count = (4 * n + mesh.boundary_faces().len()) / 2;
        if face_count > limits.maximum_faces {
            return Err(Error::ResourceLimit("unique flux faces"));
        }
        let mut faces = Vec::with_capacity(face_count);
        let mut parent: Vec<_> = (0..n).collect();
        let mut cursor = 0;
        let mut boundary = 0;
        while cursor < records.len() {
            if faces.len() % 4096 == 0 {
                check(&cancelled)?;
            }
            let r = records[cursor];
            cursor += 1;
            let neighbour = if cursor < records.len() && records[cursor].vertices == r.vertices {
                let other = records[cursor].cell;
                cursor += 1;
                let (a, b) = (
                    root(&mut parent, r.cell as usize),
                    root(&mut parent, other as usize),
                );
                parent[a.max(b)] = a.min(b);
                Some(other)
            } else {
                None
            };
            let p = r.vertices.map(|i| mesh.vertices_m()[i as usize]);
            let mut normal = (p[1] - p[0]).cross(&(p[2] - p[0]));
            let area = normal.norm() / 2.;
            normal /= 2. * area;
            if normal.dot(&(mesh.vertices_m()[r.opposite as usize] - p[0])) > 0. {
                normal = -normal;
            }
            let volume = mesh.cell_geometry()[r.cell as usize].volume_m3()
                + neighbour.map_or(0., |j| mesh.cell_geometry()[j as usize].volume_m3());
            let distance = 0.75 * (volume / area);
            let weight = area / distance;
            if !weight.is_finite()
                || weight <= 0.
                || !area.is_finite()
                || area <= 0.
                || normal.iter().any(|x| !x.is_finite())
            {
                return Err(Error::Numerical("flux face geometry"));
            }
            let boundary_index = if neighbour.is_none() {
                let b = mesh.boundary_faces()[boundary];
                let mut ids = b.vertices();
                ids.sort_unstable();
                if ids != r.vertices || b.cell() != r.cell {
                    return Err(Error::Numerical("flux boundary correspondence"));
                }
                boundary += 1;
                Some((boundary - 1) as u32)
            } else {
                None
            };
            faces.push(FluxFace {
                vertices: r.vertices,
                owner: r.cell,
                neighbour,
                boundary_index,
                outward_normal: [normal.x, normal.y, normal.z],
                area_m2: area,
                weight_m: weight,
            });
        }
        let mut roots = Vec::new();
        let mut root_to_component = vec![usize::MAX; n];
        let mut components = Vec::with_capacity(n);
        for i in 0..n {
            if i % 4096 == 0 {
                check(&cancelled)?;
            }
            let r = root(&mut parent, i);
            if root_to_component[r] == usize::MAX {
                root_to_component[r] = roots.len();
                roots.push(r);
            }
            components.push(root_to_component[r]);
        }
        check(&cancelled)?;
        Ok(Self {
            mesh,
            faces,
            components,
            roots,
        })
    }
    pub fn mesh(&self) -> &'m TetrahedralMesh {
        self.mesh
    }
    pub fn faces(&self) -> &[FluxFace] {
        &self.faces
    }
    pub fn cell_components(&self) -> &[usize] {
        &self.components
    }

    pub fn project<'t>(
        &'t self,
        velocity: &[[Velocity; 3]],
        boundary: &[BoundaryFlux],
        options: ProjectionOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<ConservativeFlux<'t, 'm>> {
        check(&cancelled)?;
        if options.maximum_iterations == 0
            || options.maximum_face_visits == 0
            || !options.absolute_balance_tolerance.value.is_finite()
            || options.absolute_balance_tolerance.value < 0.
            || !options.relative_balance_tolerance.is_finite()
            || !(0.0..1.0).contains(&options.relative_balance_tolerance)
            || (options.absolute_balance_tolerance.value == 0.
                && options.relative_balance_tolerance == 0.)
        {
            return Err(Error::InvalidInput("flux projection options"));
        }
        if velocity.len() != self.mesh.vertices_m().len()
            || velocity.iter().flatten().any(|v| !v.value.is_finite())
            || boundary.len() != self.mesh.boundary_faces().len()
            || boundary
                .iter()
                .any(|v| matches!(v, BoundaryFlux::Prescribed(q) if !q.value.is_finite()))
        {
            return Err(Error::InvalidInput(
                "flux projection input dimensions or values",
            ));
        }
        let n = self.mesh.cells().len();
        let mut work = Work {
            visits: 0,
            maximum: options.maximum_face_visits,
            cancelled: &cancelled,
        };
        work.charge(self.faces.len())?;
        let mut initial = Vec::with_capacity(self.faces.len());
        let mut weights = Vec::with_capacity(self.faces.len());
        let mut open = vec![false; self.roots.len()];
        let mut boundary_sum: Vec<_> = (0..self.roots.len()).map(|_| Sum::default()).collect();
        let mut prescribed_change = 0.0_f64;
        for (i, f) in self.faces.iter().enumerate() {
            if i % 4096 == 0 {
                check(&cancelled)?;
            }
            let u = std::array::from_fn(|axis| {
                f.vertices
                    .iter()
                    .map(|&v| velocity[v as usize][axis].value / 3.)
                    .sum()
            });
            let raw = f.area_m2 * dot(u, f.outward_normal);
            let (q, weight) = match f.boundary_index.map(|b| boundary[b as usize]) {
                Some(BoundaryFlux::Prescribed(q)) => {
                    prescribed_change = prescribed_change.max((q.value - raw).abs());
                    (q.value, 0.)
                }
                Some(BoundaryFlux::Correctable) => {
                    open[self.components[f.owner as usize]] = true;
                    (raw, f.weight_m)
                }
                None => (raw, f.weight_m),
            };
            if !raw.is_finite() || !q.is_finite() || !prescribed_change.is_finite() {
                return Err(Error::Numerical("face flow overflow"));
            }
            if f.boundary_index.is_some() {
                boundary_sum[self.components[f.owner as usize]].add(q);
            }
            initial.push(q);
            weights.push(weight);
        }
        let scale = peak(&initial).max(f64::MIN_POSITIVE);
        let tolerance =
            options.absolute_balance_tolerance.value + options.relative_balance_tolerance * scale;
        if !tolerance.is_finite() || tolerance <= 0. {
            return Err(Error::Numerical("flux tolerance range"));
        }
        for (i, sum) in boundary_sum.iter().enumerate() {
            if !sum.value().is_finite() {
                return Err(Error::Numerical("component boundary sum"));
            }
            if !open[i] && sum.value().abs() > tolerance {
                return Err(Error::InvalidInput(
                    "incompatible prescribed flux in a closed component",
                ));
            }
        }
        let mut pinned = vec![false; n];
        for (i, &r) in self.roots.iter().enumerate() {
            if !open[i] {
                pinned[r] = true;
            }
        }
        let initial_balance = self.balance(&initial, &mut work)?;
        let mut corrected = initial.clone();
        let mut potential = vec![0.; n];
        let mut iterations = 0;
        if peak(&initial_balance) > tolerance {
            let weight_scale = peak(&weights);
            if weight_scale <= 0. {
                return Err(Error::Numerical("no adjustable flux faces"));
            }
            for w in &mut weights {
                *w /= weight_scale;
            }
            let mut diagonal = vec![0.; n];
            work.charge(self.faces.len())?;
            for (i, (f, &w)) in self.faces.iter().zip(&weights).enumerate() {
                if i % 4096 == 0 {
                    check(&cancelled)?;
                }
                diagonal[f.owner as usize] += w;
                if let Some(j) = f.neighbour {
                    diagonal[j as usize] += w;
                }
            }
            for (i, d) in diagonal.iter_mut().enumerate() {
                if pinned[i] {
                    *d = 1.;
                }
                if !d.is_finite() || *d <= 0. {
                    return Err(Error::Numerical("singular flux projection diagonal"));
                }
            }
            let rhs: Vec<_> = initial_balance
                .iter()
                .enumerate()
                .map(|(i, b)| if pinned[i] { 0. } else { -b / scale })
                .collect();
            let mut x = vec![0.; n];
            let mut residual = rhs.clone();
            let preconditioner =
                IncompleteCholesky::new(&self.faces, &weights, &pinned, diagonal, &mut work)?;
            let mut z = vec![0.; n];
            preconditioner.solve(&residual, &mut z, &mut work)?;
            let mut direction = z.clone();
            let mut product = vec![0.; n];
            let mut rho = inner(&residual, &z)?;
            // Anchoring removes one equation per closed component. A stricter
            // reduced residual controls the omitted equation too; all original
            // cell equations are still checked after reconstruction.
            let target = (tolerance / scale)
                / if open.iter().any(|x| !x) {
                    (n as f64).sqrt() * 4.
                } else {
                    4.
                };
            let mut converged = false;
            for iteration in 1..=options.maximum_iterations {
                check(&cancelled)?;
                self.apply(&weights, &pinned, &direction, &mut product, &mut work)?;
                let denom = inner(&direction, &product)?;
                if denom <= 0. || rho <= 0. {
                    return Err(Error::Numerical(
                        "flux projection conjugate gradient breakdown",
                    ));
                }
                let alpha = rho / denom;
                for i in 0..n {
                    x[i] += alpha * direction[i];
                    residual[i] -= alpha * product[i];
                }
                finite(&x)?;
                finite(&residual)?;
                iterations = iteration;
                let small = inner(&residual, &residual)?.sqrt() <= target;
                // Certify with the true residual before accepting; periodic
                // replacement limits recursive residual drift on long solves.
                let replace = small || iteration % 256 == 0;
                if replace {
                    self.apply(&weights, &pinned, &x, &mut product, &mut work)?;
                    for i in 0..n {
                        residual[i] = rhs[i] - product[i];
                    }
                    if inner(&residual, &residual)?.sqrt() <= target {
                        converged = true;
                        break;
                    }
                }
                preconditioner.solve(&residual, &mut z, &mut work)?;
                let next_rho = inner(&residual, &z)?;
                // A false small-residual signal requires a restart. Ordinary
                // replacement retains the conjugate direction to avoid losing
                // the long-wavelength modes on elongated meshes.
                let beta = if small { 0. } else { next_rho / rho };
                for i in 0..n {
                    direction[i] = z[i] + beta * direction[i];
                }
                rho = next_rho;
            }
            if !converged {
                return Err(Error::ResourceLimit("flux projection iteration budget"));
            }
            work.charge(self.faces.len())?;
            for (i, f) in self.faces.iter().enumerate() {
                if i % 4096 == 0 {
                    check(&cancelled)?;
                }
                if weights[i] != 0. {
                    corrected[i] += scale
                        * weights[i]
                        * (x[f.owner as usize] - f.neighbour.map_or(0., |j| x[j as usize]));
                }
            }
            for (p, x) in potential.iter_mut().zip(x) {
                *p = (x * scale) / weight_scale;
            }
        }
        finite(&corrected)?;
        finite(&potential)?;
        let balance = self.balance(&corrected, &mut work)?;
        if peak(&balance) > tolerance {
            return Err(Error::Numerical("flux projection final cell conservation"));
        }
        work.charge(self.faces.len())?;
        let mut objective = Sum::default();
        let mut maximum_correction = 0.0_f64;
        for (i, f) in self.faces.iter().enumerate() {
            if i % 4096 == 0 {
                check(&cancelled)?;
            }
            if let Some(BoundaryFlux::Prescribed(q)) =
                f.boundary_index.map(|b| boundary[b as usize])
            {
                if corrected[i].to_bits() != q.value.to_bits() {
                    return Err(Error::Numerical("prescribed flux changed"));
                }
            } else {
                let delta = corrected[i] - initial[i];
                maximum_correction = maximum_correction.max(delta.abs());
                objective.add((delta / f.weight_m.sqrt()).powi(2));
            }
        }
        if !objective.value().is_finite() {
            return Err(Error::Numerical("flux objective overflow"));
        }
        check(&cancelled)?;
        let diagnostics = ProjectionDiagnostics {
            iterations,
            face_visits: work.visits,
            components: self.roots.len(),
            closed_components: open.iter().filter(|x| !**x).count(),
            balance_tolerance_m3_s: tolerance,
            maximum_initial_cell_balance_m3_s: peak(&initial_balance),
            maximum_final_cell_balance_m3_s: peak(&balance),
            maximum_free_face_correction_m3_s: maximum_correction,
            maximum_prescribed_boundary_change_m3_s: prescribed_change,
            weighted_correction_squared_m5_s2: objective.value(),
        };
        Ok(ConservativeFlux {
            topology: self,
            initial,
            corrected,
            balance,
            potential,
            diagnostics,
        })
    }
    fn balance(&self, q: &[f64], work: &mut Work<'_>) -> Result<Vec<f64>> {
        work.charge(self.faces.len())?;
        let mut b = vec![0.; self.mesh.cells().len()];
        for (i, (f, &v)) in self.faces.iter().zip(q).enumerate() {
            if i % 4096 == 0 {
                check(work.cancelled)?;
            }
            b[f.owner as usize] += v;
            if let Some(j) = f.neighbour {
                b[j as usize] -= v;
            }
        }
        finite(&b)?;
        Ok(b)
    }
    fn apply(
        &self,
        w: &[f64],
        pinned: &[bool],
        x: &[f64],
        y: &mut [f64],
        work: &mut Work<'_>,
    ) -> Result<()> {
        work.charge(self.faces.len())?;
        y.fill(0.);
        for (i, (f, &w)) in self.faces.iter().zip(w).enumerate() {
            if i % 4096 == 0 {
                check(work.cancelled)?;
            }
            let a = f.owner as usize;
            let delta = w * (x[a] - f.neighbour.map_or(0., |b| x[b as usize]));
            if !pinned[a] {
                y[a] += delta;
            }
            if let Some(b) = f.neighbour
                && !pinned[b as usize]
            {
                y[b as usize] -= delta;
            }
        }
        for (i, &pin) in pinned.iter().enumerate() {
            if pin {
                y[i] = x[i];
            }
        }
        finite(y)
    }
}

/// Zero-fill incomplete Cholesky of the symmetric anchored graph Laplacian.
/// At most one lower entry per internal face; tetrahedral row degree <= 4.
struct IncompleteCholesky {
    offsets: Vec<usize>,
    entries: Vec<LowerEntry>,
    diagonal: Vec<f64>,
}
#[derive(Clone, Copy, Default)]
struct LowerEntry {
    column: usize,
    value: f64,
}
impl IncompleteCholesky {
    fn new(
        faces: &[FluxFace],
        weights: &[f64],
        pinned: &[bool],
        mut diagonal: Vec<f64>,
        work: &mut Work<'_>,
    ) -> Result<Self> {
        work.charge(faces.len())?;
        let n = diagonal.len();
        let mut offsets = vec![0; n + 1];
        for (i, f) in faces.iter().enumerate() {
            if i % 4096 == 0 {
                check(work.cancelled)?;
            }
            if let Some(j) = f.neighbour
                && !pinned[f.owner as usize]
                && !pinned[j as usize]
            {
                offsets[j as usize + 1] += 1;
            }
        }
        for i in 0..n {
            offsets[i + 1] += offsets[i];
        }
        let mut cursor = offsets[..n].to_vec();
        let mut entries = vec![LowerEntry::default(); offsets[n]];
        work.charge(faces.len())?;
        for (i, f) in faces.iter().enumerate() {
            if i % 4096 == 0 {
                check(work.cancelled)?;
            }
            if let Some(j) = f.neighbour
                && !pinned[f.owner as usize]
                && !pinned[j as usize]
            {
                entries[cursor[j as usize]] = LowerEntry {
                    column: f.owner as usize,
                    value: -weights[i],
                };
                cursor[j as usize] += 1;
            }
        }
        work.charge(entries.len().saturating_mul(8))?;
        for i in 0..n {
            if i % 4096 == 0 {
                check(work.cancelled)?;
            }
            entries[offsets[i]..offsets[i + 1]].sort_unstable_by_key(|e| e.column);
            for e in offsets[i]..offsets[i + 1] {
                let j = entries[e].column;
                let mut value = entries[e].value;
                let (mut a, mut b) = (offsets[i], offsets[j]);
                while a < e && b < offsets[j + 1] {
                    match entries[a].column.cmp(&entries[b].column) {
                        std::cmp::Ordering::Less => a += 1,
                        std::cmp::Ordering::Greater => b += 1,
                        std::cmp::Ordering::Equal => {
                            value -= entries[a].value * entries[b].value;
                            a += 1;
                            b += 1;
                        }
                    }
                }
                entries[e].value = value / diagonal[j];
            }
            let pivot = diagonal[i]
                - entries[offsets[i]..offsets[i + 1]]
                    .iter()
                    .map(|e| e.value * e.value)
                    .sum::<f64>();
            if !pivot.is_finite() || pivot <= 0. {
                return Err(Error::Numerical("incomplete Cholesky nonpositive pivot"));
            }
            diagonal[i] = pivot.sqrt();
        }
        Ok(Self {
            offsets,
            entries,
            diagonal,
        })
    }
    fn solve(&self, rhs: &[f64], result: &mut [f64], work: &mut Work<'_>) -> Result<()> {
        work.charge(self.entries.len().saturating_mul(2))?;
        result.copy_from_slice(rhs);
        for i in 0..rhs.len() {
            if i % 4096 == 0 {
                check(work.cancelled)?;
            }
            for e in &self.entries[self.offsets[i]..self.offsets[i + 1]] {
                result[i] -= e.value * result[e.column];
            }
            result[i] /= self.diagonal[i];
        }
        for i in (0..rhs.len()).rev() {
            if i % 4096 == 0 {
                check(work.cancelled)?;
            }
            result[i] /= self.diagonal[i];
            for e in &self.entries[self.offsets[i]..self.offsets[i + 1]] {
                result[e.column] -= e.value * result[i];
            }
        }
        finite(result)
    }
}

struct Work<'a> {
    visits: usize,
    maximum: usize,
    cancelled: &'a dyn Fn() -> bool,
}
impl Work<'_> {
    fn charge(&mut self, count: usize) -> Result<()> {
        if (self.cancelled)() {
            return Err(Error::Cancelled);
        }
        self.visits = self
            .visits
            .checked_add(count)
            .ok_or(Error::ResourceLimit("flux projection work"))?;
        if self.visits > self.maximum {
            return Err(Error::ResourceLimit("flux projection face visits"));
        }
        Ok(())
    }
}
