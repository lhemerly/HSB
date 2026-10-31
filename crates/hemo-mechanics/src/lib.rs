//! Isotropic linear and experimental finite-strain mechanics on SI tetrahedra.
//!
//! Research-only P1 displacement elements in the fixed reference configuration.
//! The finite-strain material and static solver are not coupled to the dynamic
//! FSI path. No tissue calibration or clinical validity is implied.
//! Near-incompressible displacement elements can lock.
pub mod dynamics;
pub mod hyperelastic;
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone, Copy)]
pub struct Material {
    pub young_modulus_pa: f64,
    pub poisson_ratio: f64,
}

impl Material {
    fn lame(self) -> Result<(f64, f64)> {
        let e = self.young_modulus_pa;
        let nu = self.poisson_ratio;
        if !e.is_finite() || e <= 0. || !nu.is_finite() || nu <= -1. || nu > 0.49 {
            return Err(Error::InvalidInput("linear elastic material"));
        }
        let mu = e / (2. * (1. + nu));
        let lambda = e * nu / ((1. + nu) * (1. - 2. * nu));
        if !mu.is_finite() || !lambda.is_finite() || mu <= 0. {
            return Err(Error::InvalidInput("linear elastic material range"));
        }
        Ok((lambda, mu))
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Constraint {
    pub vertex: usize,
    pub axis: usize,
    pub displacement_m: f64,
}

/// Constant global-coordinate traction on an explicit reference boundary face.
#[derive(Debug, Clone, Copy)]
pub struct FaceTraction {
    pub face: usize,
    pub traction_pa: [f64; 3],
}

#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub relative_tolerance: f64,
    pub absolute_tolerance_n: f64,
    pub maximum_iterations: usize,
    pub maximum_vertices: usize,
    pub maximum_cells: usize,
    /// Upper bound for `cells * (maximum_iterations + 3)`.
    pub maximum_cell_applications: usize,
    /// Maximum Frobenius norm of small strain, no greater than 0.05.
    pub maximum_strain: f64,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            relative_tolerance: 1e-9,
            absolute_tolerance_n: 1e-9,
            maximum_iterations: 2_000,
            maximum_vertices: 50_000,
            maximum_cells: 100_000,
            maximum_cell_applications: 20_000_000,
            maximum_strain: 0.05,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct CellState {
    pub strain: [[f64; 3]; 3],
    pub stress_pa: [[f64; 3]; 3],
}

#[derive(Debug)]
pub struct Evaluation {
    pub cells: Vec<CellState>,
    pub internal_force_n: Vec<[f64; 3]>,
    pub strain_energy_j: f64,
    pub maximum_strain: f64,
}

#[derive(Debug)]
pub struct Solution {
    pub displacement_m: Vec<[f64; 3]>,
    pub cell_state: Vec<CellState>,
    /// Reaction exerted by the constraints on the body; zero on free degrees.
    pub reaction_force_n: Vec<[f64; 3]>,
    pub strain_energy_j: f64,
    pub maximum_strain: f64,
    pub free_residual_norm_n: f64,
    pub rhs_norm_n: f64,
    pub iterations: usize,
}

fn validate(mesh: &TetrahedralMesh, material: Material, options: Options) -> Result<(f64, f64)> {
    if mesh.vertices_m().len() > options.maximum_vertices
        || mesh.cells().len() > options.maximum_cells
        || options.maximum_vertices == 0
        || options.maximum_cells == 0
        || options.maximum_iterations == 0
        || options.maximum_iterations > 10_000
    {
        return Err(Error::ResourceLimit("elasticity work or mesh limit"));
    }
    if !options.relative_tolerance.is_finite()
        || options.relative_tolerance <= 0.
        || options.relative_tolerance > 0.1
        || !options.absolute_tolerance_n.is_finite()
        || options.absolute_tolerance_n <= 0.
        || !options.maximum_strain.is_finite()
        || options.maximum_strain <= 0.
        || options.maximum_strain > 0.05
    {
        return Err(Error::InvalidInput("elasticity numerical options"));
    }
    material.lame()
}

fn check_cancel(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

fn element(
    displacement: &[[f64; 3]],
    ids: [u32; 4],
    gradients: &[[f64; 3]; 4],
    lambda: f64,
    mu: f64,
) -> Result<(CellState, f64)> {
    let mut grad = [[0.; 3]; 3];
    let origin = displacement[ids[0] as usize];
    for a in 1..4 {
        let value = displacement[ids[a] as usize];
        for i in 0..3 {
            for j in 0..3 {
                grad[i][j] += (value[i] - origin[i]) * gradients[a][j];
            }
        }
    }
    let mut strain = [[0.; 3]; 3];
    let mut stress = [[0.; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            strain[i][j] = (grad[i][j] + grad[j][i]) * 0.5;
        }
    }
    let trace = strain[0][0] + strain[1][1] + strain[2][2];
    let mut norm = 0f64;
    for i in 0..3 {
        for j in 0..3 {
            stress[i][j] = 2. * mu * strain[i][j] + if i == j { lambda * trace } else { 0. };
            norm = norm.hypot(strain[i][j]);
        }
    }
    if !norm.is_finite() || stress.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("elasticity element overflow"));
    }
    Ok((
        CellState {
            strain,
            stress_pa: stress,
        },
        norm,
    ))
}

fn apply(
    mesh: &TetrahedralMesh,
    u: &[[f64; 3]],
    lambda: f64,
    mu: f64,
    cancelled: &impl Fn() -> bool,
) -> Result<Vec<[f64; 3]>> {
    let mut result = vec![[0.; 3]; u.len()];
    for (idx, (&ids, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
        if idx % 1024 == 0 {
            check_cancel(cancelled)?;
        }
        let (state, _) = element(u, ids, geom.basis_gradients_per_meter(), lambda, mu)?;
        for (a, &vertex) in ids.iter().enumerate() {
            for (i, value) in result[vertex as usize].iter_mut().enumerate() {
                *value += geom.volume_m3()
                    * (0..3)
                        .map(|j| state.stress_pa[i][j] * geom.basis_gradients_per_meter()[a][j])
                        .sum::<f64>();
            }
        }
    }
    if result.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("elasticity force overflow"));
    }
    Ok(result)
}

/// Evaluate a supplied SI displacement without modifying the mesh or field.
pub fn evaluate(
    mesh: &TetrahedralMesh,
    material: Material,
    displacement_m: &[[f64; 3]],
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<Evaluation> {
    check_cancel(&cancelled)?;
    let (lambda, mu) = validate(mesh, material, options)?;
    if displacement_m.len() != mesh.vertices_m().len()
        || displacement_m.iter().flatten().any(|x| !x.is_finite())
    {
        return Err(Error::InvalidInput("elasticity displacement field"));
    }
    let force = apply(mesh, displacement_m, lambda, mu, &cancelled)?;
    let mut cells = Vec::with_capacity(mesh.cells().len());
    let mut energy = 0.;
    let mut maximum_strain = 0f64;
    for (idx, (&ids, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
        if idx % 1024 == 0 {
            check_cancel(&cancelled)?;
        }
        let (state, norm) = element(
            displacement_m,
            ids,
            geom.basis_gradients_per_meter(),
            lambda,
            mu,
        )?;
        maximum_strain = maximum_strain.max(norm);
        energy += 0.5
            * geom.volume_m3()
            * (0..3)
                .flat_map(|i| (0..3).map(move |j| state.stress_pa[i][j] * state.strain[i][j]))
                .sum::<f64>();
        cells.push(state);
    }
    if !energy.is_finite() || energy < -1e-18 {
        return Err(Error::Numerical("elasticity energy"));
    }
    if maximum_strain > options.maximum_strain {
        return Err(Error::Numerical("small strain limit exceeded"));
    }
    Ok(Evaluation {
        cells,
        internal_force_n: force,
        strain_energy_j: energy,
        maximum_strain,
    })
}

fn find(parent: &mut [usize], mut i: usize) -> usize {
    while parent[i] != i {
        parent[i] = parent[parent[i]];
        i = parent[i];
    }
    i
}

fn validate_constraints(
    mesh: &TetrahedralMesh,
    fixed: &[[Option<f64>; 3]],
    cancelled: &impl Fn() -> bool,
) -> Result<()> {
    let mut parent: Vec<_> = (0..mesh.cells().len()).collect();
    let mut faces = HashMap::<[u32; 3], usize>::new();
    for (i, cell) in mesh.cells().iter().enumerate() {
        if i % 1024 == 0 {
            check_cancel(cancelled)?;
        }
        for omitted in 0..4 {
            let mut face = [0; 3];
            let mut pos = 0;
            for (j, &vertex) in cell.iter().enumerate() {
                if j != omitted {
                    face[pos] = vertex;
                    pos += 1;
                }
            }
            face.sort_unstable();
            if let Some(&other) = faces.get(&face) {
                let a = find(&mut parent, i);
                let b = find(&mut parent, other);
                parent[a] = b;
            } else {
                faces.insert(face, i);
            }
        }
    }
    let mut owners = vec![usize::MAX; mesh.vertices_m().len()];
    let mut groups: HashMap<usize, Vec<usize>> = HashMap::new();
    for (i, cell) in mesh.cells().iter().enumerate() {
        let root = find(&mut parent, i);
        for &vertex in cell {
            let v = vertex as usize;
            if owners[v] == usize::MAX {
                owners[v] = root;
                groups.entry(root).or_default().push(v);
            } else if owners[v] != root {
                return Err(Error::InvalidInput(
                    "elasticity components must be face-connected",
                ));
            }
        }
    }
    for vertices in groups.values() {
        check_cancel(cancelled)?;
        let mut min = [f64::INFINITY; 3];
        let mut max = [f64::NEG_INFINITY; 3];
        for &v in vertices {
            for a in 0..3 {
                let x = mesh.vertices_m()[v][a];
                min[a] = min[a].min(x);
                max[a] = max[a].max(x);
            }
        }
        let scale = (0..3).map(|a| max[a] - min[a]).fold(0f64, f64::max);
        if !scale.is_finite() || scale <= 0. {
            return Err(Error::InvalidInput("elasticity component scale"));
        }
        let mut gram = [[0.; 6]; 6];
        for &v in vertices {
            let p = std::array::from_fn::<_, 3, _>(|a| {
                (mesh.vertices_m()[v][a] - (min[a] + 0.5 * (max[a] - min[a]))) / scale
            });
            let rows = [
                [1., 0., 0., 0., p[2], -p[1]],
                [0., 1., 0., -p[2], 0., p[0]],
                [0., 0., 1., p[1], -p[0], 0.],
            ];
            for (axis, row) in rows.iter().enumerate() {
                if fixed[v][axis].is_some() {
                    for (i, gram_row) in gram.iter_mut().enumerate() {
                        for (j, entry) in gram_row.iter_mut().enumerate() {
                            *entry += row[i] * row[j];
                        }
                    }
                }
            }
        }
        let largest = (0..6).map(|i| gram[i][i].abs()).fold(0f64, f64::max);
        if largest == 0. {
            return Err(Error::InvalidInput("elasticity rigid modes unconstrained"));
        }
        for col in 0..6 {
            let pivot = (col..6)
                .max_by(|&a, &b| gram[a][col].abs().total_cmp(&gram[b][col].abs()))
                .unwrap();
            if gram[pivot][col].abs() <= largest * 1e-12 {
                return Err(Error::InvalidInput("elasticity rigid modes unconstrained"));
            }
            gram.swap(col, pivot);
            let pivot_row = gram[col];
            for row in col + 1..6 {
                let factor = gram[row][col] / gram[col][col];
                for (value, reference) in gram[row][col..].iter_mut().zip(&pivot_row[col..]) {
                    *value -= factor * reference;
                }
            }
        }
    }
    Ok(())
}

fn dot(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| (0..3).map(|i| x[i] * y[i]).sum::<f64>())
        .sum()
}

/// Solve a static equilibrium with explicit loads and displacement constraints.
/// Tractions and forces are applied to the reference geometry. Failure returns
/// no partial solution; loads and mesh are not mutated.
pub fn solve(
    mesh: &TetrahedralMesh,
    material: Material,
    nodal_force_n: &[[f64; 3]],
    tractions: &[FaceTraction],
    constraints: &[Constraint],
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<Solution> {
    check_cancel(&cancelled)?;
    let (lambda, mu) = validate(mesh, material, options)?;
    if mesh
        .cells()
        .len()
        .saturating_mul(options.maximum_iterations.saturating_add(3))
        > options.maximum_cell_applications
    {
        return Err(Error::ResourceLimit("elasticity work budget"));
    }
    let n = mesh.vertices_m().len();
    if nodal_force_n.len() != n
        || nodal_force_n.iter().flatten().any(|x| !x.is_finite())
        || constraints.len() > n.saturating_mul(3)
        || tractions.len() > mesh.boundary_faces().len()
    {
        return Err(Error::InvalidInput("elasticity input dimensions"));
    }
    let mut fixed = vec![[None; 3]; n];
    for c in constraints {
        if c.vertex >= n
            || c.axis >= 3
            || !c.displacement_m.is_finite()
            || fixed[c.vertex][c.axis].is_some()
        {
            return Err(Error::InvalidInput("elasticity displacement constraint"));
        }
        fixed[c.vertex][c.axis] = Some(c.displacement_m);
    }
    validate_constraints(mesh, &fixed, &cancelled)?;
    let mut force = nodal_force_n.to_vec();
    let mut seen = HashSet::new();
    for t in tractions {
        if t.face >= mesh.boundary_faces().len()
            || !seen.insert(t.face)
            || t.traction_pa.iter().any(|x| !x.is_finite())
        {
            return Err(Error::InvalidInput("elasticity face traction"));
        }
        let face = mesh.boundary_faces()[t.face];
        for v in face.vertices() {
            for (value, traction) in force[v as usize].iter_mut().zip(t.traction_pa) {
                *value += face.area_m2() * traction / 3.;
            }
        }
    }
    if force.iter().flatten().any(|v| !v.is_finite()) {
        return Err(Error::Numerical("elasticity load overflow"));
    }
    let mut prescribed = vec![[0.; 3]; n];
    for i in 0..n {
        for a in 0..3 {
            prescribed[i][a] = fixed[i][a].unwrap_or(0.);
        }
    }
    let kg = apply(mesh, &prescribed, lambda, mu, &cancelled)?;
    let mut rhs = vec![[0.; 3]; n];
    let mut diag = vec![[0.; 3]; n];
    for i in 0..n {
        for a in 0..3 {
            if fixed[i][a].is_none() {
                rhs[i][a] = force[i][a] - kg[i][a];
            }
        }
    }
    for (&ids, geom) in mesh.cells().iter().zip(mesh.cell_geometry()) {
        for (a, &v) in ids.iter().enumerate() {
            let g = geom.basis_gradients_per_meter()[a];
            let norm = g.iter().map(|x| x * x).sum::<f64>();
            for (axis, gradient) in g.iter().enumerate() {
                diag[v as usize][axis] +=
                    geom.volume_m3() * (mu * norm + (lambda + mu) * gradient * gradient);
            }
        }
    }
    for i in 0..n {
        for a in 0..3 {
            if fixed[i][a].is_none() && (!diag[i][a].is_finite() || diag[i][a] <= 0.) {
                return Err(Error::Numerical("elasticity preconditioner"));
            }
        }
    }
    let rhs_norm = dot(&rhs, &rhs).sqrt();
    if !rhs_norm.is_finite() {
        return Err(Error::Numerical("elasticity residual overflow"));
    }
    let threshold = options
        .absolute_tolerance_n
        .max(options.relative_tolerance * rhs_norm);
    let mut x = vec![[0.; 3]; n];
    let mut residual = rhs.clone();
    let mut z = vec![[0.; 3]; n];
    for i in 0..n {
        for a in 0..3 {
            if fixed[i][a].is_none() {
                z[i][a] = residual[i][a] / diag[i][a];
            }
        }
    }
    let mut direction = z.clone();
    let mut rz = dot(&residual, &z);
    let mut iterations = 0usize;
    while dot(&residual, &residual).sqrt() > threshold {
        check_cancel(&cancelled)?;
        if iterations >= options.maximum_iterations {
            return Err(Error::ResourceLimit("elasticity iteration limit"));
        }
        let mut ad = apply(mesh, &direction, lambda, mu, &cancelled)?;
        for i in 0..n {
            for a in 0..3 {
                if fixed[i][a].is_some() {
                    ad[i][a] = 0.;
                }
            }
        }
        let curvature = dot(&direction, &ad);
        if !curvature.is_finite() || curvature <= 0. || !rz.is_finite() || rz <= 0. {
            return Err(Error::Numerical("elasticity nonpositive curvature"));
        }
        let alpha = rz / curvature;
        for i in 0..n {
            for a in 0..3 {
                x[i][a] += alpha * direction[i][a];
                residual[i][a] -= alpha * ad[i][a];
            }
        }
        iterations += 1;
        if dot(&residual, &residual).sqrt() <= threshold {
            break;
        }
        for i in 0..n {
            for a in 0..3 {
                z[i][a] = if fixed[i][a].is_none() {
                    residual[i][a] / diag[i][a]
                } else {
                    0.
                };
            }
        }
        let next = dot(&residual, &z);
        if !next.is_finite() || next <= 0. {
            return Err(Error::Numerical("elasticity preconditioned residual"));
        }
        let beta = next / rz;
        for i in 0..n {
            for a in 0..3 {
                direction[i][a] = z[i][a] + beta * direction[i][a];
            }
        }
        rz = next;
    }
    let displacement: Vec<_> = x
        .iter()
        .zip(&prescribed)
        .map(|(a, b)| std::array::from_fn(|j| a[j] + b[j]))
        .collect();
    let evaluation = evaluate(mesh, material, &displacement, options, &cancelled)?;
    let mut reaction = vec![[0.; 3]; n];
    let mut free_residual = vec![[0.; 3]; n];
    for i in 0..n {
        for a in 0..3 {
            let r = evaluation.internal_force_n[i][a] - force[i][a];
            if fixed[i][a].is_some() {
                reaction[i][a] = r;
            } else {
                free_residual[i][a] = r;
            }
        }
    }
    let true_norm = dot(&free_residual, &free_residual).sqrt();
    if !true_norm.is_finite() || true_norm > threshold {
        return Err(Error::Numerical("elasticity true residual tolerance"));
    }
    Ok(Solution {
        displacement_m: displacement,
        cell_state: evaluation.cells,
        reaction_force_n: reaction,
        strain_energy_j: evaluation.strain_energy_j,
        maximum_strain: evaluation.maximum_strain,
        free_residual_norm_n: true_norm,
        rhs_norm_n: rhs_norm,
        iterations,
    })
}
