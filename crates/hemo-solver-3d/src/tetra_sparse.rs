//! Bounded CSR, ILU(0) and restarted left-preconditioned GMRES for tetra flow.
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;
use std::{
    collections::BTreeSet,
    ops::{Index, IndexMut},
};

const ZERO: f64 = 0.;
#[derive(Debug, Clone, Copy)]
pub struct SparseOptions {
    pub maximum_nonzeros: usize,
    pub maximum_iterations: usize,
    /// Limits sparse coefficient visits and, when enabled, a conservative
    /// dense-factorization charge.
    pub maximum_work: usize,
    pub restart: usize,
    /// Relative true L2 residual required before returning the iterative solution.
    pub relative_residual_tolerance: f64,
    /// Minimum absolute ILU pivot after row scaling; no pivot modification is performed.
    pub minimum_ilu_pivot: f64,
    /// Opt-in pivoted dense fallback after an ILU pivot failure, GMRES
    /// stagnation, or its iteration limit. Zero disables it; the hard maximum
    /// is 512 unknowns.
    pub maximum_dense_fallback_dimension: usize,
}
impl Default for SparseOptions {
    fn default() -> Self {
        Self {
            maximum_nonzeros: 3_000_000,
            maximum_iterations: 4000,
            maximum_work: 1_000_000_000,
            restart: 40,
            relative_residual_tolerance: 1e-11,
            minimum_ilu_pivot: 1e-14,
            maximum_dense_fallback_dimension: 0,
        }
    }
}
impl SparseOptions {
    pub(crate) fn validate(self) -> Result<()> {
        if self.maximum_nonzeros == 0
            || self.maximum_nonzeros > 20_000_000
            || self.maximum_iterations == 0
            || self.maximum_iterations > 100_000
            || self.maximum_work == 0
            || self.maximum_dense_fallback_dimension > 512
            || self.restart == 0
            || self.restart > 128
            || !self.relative_residual_tolerance.is_finite()
            || !(0. ..1.).contains(&self.relative_residual_tolerance)
            || self.relative_residual_tolerance == 0.
            || !self.minimum_ilu_pivot.is_finite()
            || self.minimum_ilu_pivot <= 0.
        {
            return Err(Error::InvalidInput("tetra sparse limits"));
        }
        Ok(())
    }
}
#[derive(Debug, Clone)]
pub(crate) struct Csr {
    offsets: Vec<usize>,
    columns: Vec<usize>,
    values: Vec<f64>,
}
impl Csr {
    /// Build an exact element-induced pattern for an arbitrary mixed space.
    pub(crate) fn from_elements(
        dimension: usize,
        elements: &[Vec<usize>],
        opts: SparseOptions,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Self> {
        opts.validate()?;
        if dimension == 0 {
            return Err(Error::InvalidInput("tetra sparse dimension"));
        }
        let mut rows = vec![BTreeSet::new(); dimension];
        let mut count = 0usize;
        for (i, element) in elements.iter().enumerate() {
            if i % 128 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            if element.iter().any(|&d| d >= dimension) {
                return Err(Error::InvalidInput("tetra sparse element index"));
            }
            for &row in element {
                for &col in element {
                    if rows[row].insert(col) {
                        count = count
                            .checked_add(1)
                            .ok_or(Error::ResourceLimit("tetra sparse pattern"))?;
                        if count > opts.maximum_nonzeros {
                            return Err(Error::ResourceLimit("tetra sparse nonzeros"));
                        }
                    }
                }
            }
        }
        let mut offsets = Vec::with_capacity(dimension + 1);
        let mut columns = Vec::with_capacity(count);
        offsets.push(0);
        for (i, row) in rows.into_iter().enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            columns.extend(row);
            offsets.push(columns.len());
        }
        Ok(Self {
            offsets,
            columns,
            values: vec![0.; count],
        })
    }
    pub(crate) fn new(
        mesh: &TetrahedralMesh,
        opts: SparseOptions,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Self> {
        opts.validate()?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let n = mesh.vertices_m().len();
        let mut neighbours = vec![BTreeSet::new(); n];
        let mut edges = 0usize;
        for (ci, cell) in mesh.cells().iter().enumerate() {
            if ci % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            for &i in cell {
                for &j in cell {
                    if neighbours[i as usize].insert(j as usize) {
                        edges = edges
                            .checked_add(1)
                            .ok_or(Error::ResourceLimit("tetra sparse pattern"))?;
                        if edges
                            .checked_mul(16)
                            .is_none_or(|x| x > opts.maximum_nonzeros)
                        {
                            return Err(Error::ResourceLimit("tetra sparse nonzeros"));
                        }
                    }
                }
            }
        }
        let dim = 4 * n;
        let mut offsets = Vec::with_capacity(dim + 1);
        let mut columns = Vec::with_capacity(edges * 16);
        offsets.push(0);
        for row in 0..dim {
            if row % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let vertex = if row < 3 * n { row / 3 } else { row - 3 * n };
            for &v in &neighbours[vertex] {
                for k in 0..3 {
                    columns.push(3 * v + k);
                }
            }
            for &v in &neighbours[vertex] {
                columns.push(3 * n + v);
            }
            offsets.push(columns.len());
        }
        let values = vec![0.; columns.len()];
        Ok(Self {
            offsets,
            columns,
            values,
        })
    }
    fn position(&self, row: usize, col: usize) -> Option<usize> {
        let start = self.offsets[row];
        self.columns[start..self.offsets[row + 1]]
            .binary_search(&col)
            .ok()
            .map(|i| i + start)
    }
    pub(crate) fn apply_constraints(
        &mut self,
        rhs: &mut [f64],
        constraints: &[(usize, f64)],
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        let n = rhs.len();
        let mut fixed = vec![None; n];
        for &(i, v) in constraints {
            if i >= n || fixed[i].replace(v).is_some() {
                return Err(Error::InvalidInput("tetra sparse duplicate constraint"));
            }
        }
        for i in 0..n {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            if let Some(value) = fixed[i] {
                for p in self.offsets[i]..self.offsets[i + 1] {
                    self.values[p] = if self.columns[p] == i { 1. } else { 0. };
                }
                rhs[i] = value;
            } else {
                for p in self.offsets[i]..self.offsets[i + 1] {
                    if let Some(value) = fixed[self.columns[p]] {
                        rhs[i] -= self.values[p] * value;
                        self.values[p] = 0.;
                    }
                }
            }
        }
        Ok(())
    }
    pub(crate) fn scale_rows(
        &mut self,
        rhs: &mut [f64],
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        for (i, b) in rhs.iter_mut().enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let range = self.offsets[i]..self.offsets[i + 1];
            let scale = self.values[range.clone()]
                .iter()
                .fold(0f64, |a, v| a.max(v.abs()));
            if !scale.is_finite() || scale <= 0. || !b.is_finite() {
                return Err(Error::Numerical("tetra sparse matrix row"));
            }
            for v in &mut self.values[range] {
                *v /= scale;
            }
            *b /= scale;
        }
        Ok(())
    }
    pub(crate) fn residual(
        &self,
        x: &[f64],
        b: &[f64],
        cancelled: &impl Fn() -> bool,
    ) -> Result<f64> {
        let mut maxr: f64 = 0.;
        let mut scale: f64 = 0.;
        for (i, &rhs) in b.iter().enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let mut sum = 0.;
            let mut size = rhs.abs();
            for p in self.offsets[i]..self.offsets[i + 1] {
                let v = self.values[p] * x[self.columns[p]];
                sum += v;
                size += v.abs();
            }
            maxr = maxr.max((sum - rhs).abs());
            scale = scale.max(size);
        }
        let v = if scale == 0. { maxr } else { maxr / scale };
        if !v.is_finite() {
            return Err(Error::Numerical("tetra sparse residual"));
        }
        Ok(v)
    }
}
impl Index<(usize, usize)> for Csr {
    type Output = f64;
    fn index(&self, (r, c): (usize, usize)) -> &f64 {
        self.position(r, c).map_or(&ZERO, |i| &self.values[i])
    }
}
impl IndexMut<(usize, usize)> for Csr {
    fn index_mut(&mut self, (r, c): (usize, usize)) -> &mut f64 {
        let i = self
            .position(r, c)
            .expect("element assembly must stay in tetra pattern");
        &mut self.values[i]
    }
}
struct Work {
    remaining: usize,
}
impl Work {
    fn charge(&mut self, n: usize) -> Result<()> {
        self.remaining = self
            .remaining
            .checked_sub(n)
            .ok_or(Error::ResourceLimit("tetra sparse work"))?;
        Ok(())
    }
}
fn finite(x: &[f64]) -> Result<()> {
    if x.iter().any(|v| !v.is_finite()) {
        Err(Error::Numerical("tetra sparse nonfinite"))
    } else {
        Ok(())
    }
}
fn dot(a: &[f64], b: &[f64]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}
fn norm(a: &[f64]) -> f64 {
    dot(a, a).sqrt()
}
fn multiply(
    a: &Csr,
    x: &[f64],
    work: &mut Work,
    cancelled: &impl Fn() -> bool,
) -> Result<Vec<f64>> {
    let mut out = vec![0.; x.len()];
    for (i, slot) in out.iter_mut().enumerate() {
        if i % 1024 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let range = a.offsets[i]..a.offsets[i + 1];
        work.charge(range.len())?;
        for p in range {
            *slot += a.values[p] * x[a.columns[p]];
        }
    }
    finite(&out)?;
    Ok(out)
}
fn factor(
    a: &Csr,
    opts: SparseOptions,
    work: &mut Work,
    cancelled: &impl Fn() -> bool,
) -> Result<Csr> {
    let mut lu = a.clone();
    let n = lu.offsets.len() - 1;
    let mut updates = 0usize;
    for i in 0..n {
        if i % 256 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let start = lu.offsets[i];
        let end = lu.offsets[i + 1];
        work.charge(end - start)?;
        for p in start..end {
            let k = lu.columns[p];
            if k >= i {
                break;
            }
            let kp = lu
                .position(k, k)
                .ok_or(Error::Numerical("tetra ILU missing diagonal"))?;
            let pivot = lu.values[kp];
            if !pivot.is_finite() || pivot.abs() < opts.minimum_ilu_pivot {
                return Err(Error::Numerical("tetra ILU pivot"));
            }
            let l = lu.values[p] / pivot;
            lu.values[p] = l;
            for q in kp + 1..lu.offsets[k + 1] {
                updates = updates.wrapping_add(1);
                if updates & 4095 == 0 && cancelled() {
                    return Err(Error::Cancelled);
                }
                work.charge(1)?;
                let col = lu.columns[q];
                if let Some(at) = lu.position(i, col) {
                    lu.values[at] -= l * lu.values[q];
                }
            }
        }
        let diag = lu
            .position(i, i)
            .ok_or(Error::Numerical("tetra ILU missing diagonal"))?;
        if !lu.values[diag].is_finite() || lu.values[diag].abs() < opts.minimum_ilu_pivot {
            return Err(Error::Numerical("tetra ILU pivot"));
        }
    }
    finite(&lu.values)?;
    Ok(lu)
}
fn precondition(
    lu: &Csr,
    b: &[f64],
    work: &mut Work,
    cancelled: &impl Fn() -> bool,
) -> Result<Vec<f64>> {
    let n = b.len();
    let mut x = b.to_vec();
    for i in 0..n {
        if i % 1024 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let range = lu.offsets[i]..lu.offsets[i + 1];
        work.charge(range.len())?;
        for p in range {
            let j = lu.columns[p];
            if j >= i {
                break;
            }
            x[i] -= lu.values[p] * x[j];
        }
    }
    for i in (0..n).rev() {
        if i % 1024 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let range = lu.offsets[i]..lu.offsets[i + 1];
        work.charge(range.len())?;
        let mut diagonal = 0.;
        for p in range {
            let j = lu.columns[p];
            if j == i {
                diagonal = lu.values[p];
            } else if j > i {
                x[i] -= lu.values[p] * x[j];
            }
        }
        x[i] /= diagonal;
    }
    finite(&x)?;
    Ok(x)
}
/// Returns the true L2 residual at restart boundaries. All residuals are for
/// the row-scaled constrained system; caller additionally checks backward error.
pub(crate) struct SparseSolution {
    pub values: Vec<f64>,
    pub iterations: usize,
    pub coefficient_visits: usize,
    pub dense_fallback: bool,
}

// The pivoted dense LU is deliberately limited to small systems. Charge an
// upper bound before allocating or factoring. nalgebra's factorization itself
// is not interruptible, so cancellation is checked immediately around it.
fn dense_fallback(
    a: &Csr,
    b: &[f64],
    opts: SparseOptions,
    work: &mut Work,
    iterations: usize,
    cancelled: &impl Fn() -> bool,
) -> Result<SparseSolution> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let n = b.len();
    let bnorm = norm(b);
    if !bnorm.is_finite() {
        return Err(Error::Numerical("tetra GMRES rhs norm"));
    }
    let square = n
        .checked_mul(n)
        .ok_or(Error::ResourceLimit("tetra dense work"))?;
    let charge = square
        .checked_mul(n)
        .and_then(|v| v.checked_mul(2))
        .and_then(|v| square.checked_mul(4).and_then(|s| v.checked_add(s)))
        .ok_or(Error::ResourceLimit("tetra dense work"))?;
    work.charge(charge)?;
    let mut dense = nalgebra::DMatrix::<f64>::zeros(n, n);
    for row in 0..n {
        if row % 128 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for k in a.offsets[row]..a.offsets[row + 1] {
            dense[(row, a.columns[k])] = a.values[k];
        }
    }
    let rhs = nalgebra::DVector::from_column_slice(b);
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let lu = dense.lu();
    let mut x = lu
        .solve(&rhs)
        .ok_or(Error::Numerical("tetra dense fallback singular"))?;
    if cancelled() {
        return Err(Error::Cancelled);
    }
    finite(x.as_slice())?;
    let target = opts.relative_residual_tolerance * bnorm;
    // Reuse the factorization for a bounded number of residual corrections.
    // Every correction is charged before the dense triangular solves; the CSR
    // residual multiplication is charged separately by `multiply`.
    for refinement in 0..=3 {
        let ax = multiply(a, x.as_slice(), work, cancelled)?;
        let residual = b.iter().zip(ax).map(|(y, z)| y - z).collect::<Vec<_>>();
        let residual_norm = norm(&residual);
        if !residual_norm.is_finite() {
            return Err(Error::Numerical("tetra dense fallback residual"));
        }
        if residual_norm <= target {
            return Ok(SparseSolution {
                values: x.as_slice().to_vec(),
                iterations,
                coefficient_visits: opts.maximum_work - work.remaining,
                dense_fallback: true,
            });
        }
        if refinement == 3 {
            break;
        }
        work.charge(
            square
                .checked_mul(2)
                .ok_or(Error::ResourceLimit("tetra dense work"))?,
        )?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let correction = lu
            .solve(&nalgebra::DVector::from_column_slice(&residual))
            .ok_or(Error::Numerical("tetra dense fallback singular"))?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        finite(correction.as_slice())?;
        x += correction;
        finite(x.as_slice())?;
    }
    Err(Error::Numerical("tetra dense fallback residual"))
}

pub(crate) fn solve(
    a: &Csr,
    b: &[f64],
    opts: SparseOptions,
    cancelled: &impl Fn() -> bool,
) -> Result<SparseSolution> {
    solve_with_initial(a, b, opts, None, cancelled)
}

/// Solve the same scaled system with an optional initial vector. The accepted
/// result must satisfy the same true-residual and work limits as a cold solve.
pub(crate) fn solve_with_initial(
    a: &Csr,
    b: &[f64],
    opts: SparseOptions,
    initial: Option<&[f64]>,
    cancelled: &impl Fn() -> bool,
) -> Result<SparseSolution> {
    opts.validate()?;
    let n = b.len();
    if initial.is_some_and(|x| x.len() != n || x.iter().any(|v| !v.is_finite())) {
        return Err(Error::InvalidInput("tetra sparse initial guess"));
    }
    let mut work = Work {
        remaining: opts.maximum_work,
    };
    let lu = match factor(a, opts, &mut work, cancelled) {
        Ok(lu) => lu,
        Err(Error::Numerical("tetra ILU pivot")) if n <= opts.maximum_dense_fallback_dimension => {
            return dense_fallback(a, b, opts, &mut work, 0, cancelled);
        }
        Err(e) => return Err(e),
    };
    let mut x = initial.map_or_else(|| vec![0.; n], <[f64]>::to_vec);
    let bnorm = norm(b);
    if !bnorm.is_finite() {
        return Err(Error::Numerical("tetra GMRES rhs norm"));
    }
    if bnorm == 0. {
        return Ok(SparseSolution {
            values: vec![0.; n],
            iterations: 0,
            coefficient_visits: opts.maximum_work - work.remaining,
            dense_fallback: false,
        });
    }
    let target = opts.relative_residual_tolerance * bnorm;
    let mut count = 0;
    let mut progress_norm = bnorm;
    let mut progress_iteration = 0usize;
    loop {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let ax = multiply(a, &x, &mut work, cancelled)?;
        let residual = b.iter().zip(ax).map(|(y, z)| y - z).collect::<Vec<_>>();
        let true_norm = norm(&residual);
        if !true_norm.is_finite() {
            return Err(Error::Numerical("tetra GMRES residual"));
        }
        if true_norm <= target {
            return Ok(SparseSolution {
                values: x,
                iterations: count,
                coefficient_visits: opts.maximum_work - work.remaining,
                dense_fallback: false,
            });
        }
        // Only an explicitly enabled dense fallback may short-circuit GMRES.
        // Require a 10% reduction within 256 iterations of the last such
        // reduction; the fallback still has to meet the same true residual.
        if n <= opts.maximum_dense_fallback_dimension {
            if true_norm < 0.9 * progress_norm {
                progress_norm = true_norm;
                progress_iteration = count;
            } else if count.saturating_sub(progress_iteration) >= 256 {
                return dense_fallback(a, b, opts, &mut work, count, cancelled);
            }
        }
        if count >= opts.maximum_iterations {
            if n <= opts.maximum_dense_fallback_dimension {
                return dense_fallback(a, b, opts, &mut work, count, cancelled);
            }
            return Err(Error::ResourceLimit("tetra GMRES iterations"));
        }
        let z = precondition(&lu, &residual, &mut work, cancelled)?;
        let beta = norm(&z);
        if !beta.is_finite() || beta == 0. {
            return Err(Error::Numerical("tetra GMRES preconditioned residual"));
        }
        let width = opts.restart.min(opts.maximum_iterations - count);
        let mut basis = Vec::with_capacity(width + 1);
        basis.push(z.iter().map(|v| v / beta).collect::<Vec<_>>());
        let mut h = vec![vec![0.; width]; width + 1];
        let mut cs = vec![0.; width];
        let mut sn = vec![0.; width];
        let mut g = vec![0.; width + 1];
        g[0] = beta;
        let mut used = 0;
        for j in 0..width {
            let av = multiply(a, &basis[j], &mut work, cancelled)?;
            let mut v = precondition(&lu, &av, &mut work, cancelled)?;
            for _ in 0..2 {
                for i in 0..=j {
                    let d = dot(&v, &basis[i]);
                    h[i][j] += d;
                    for (x, q) in v.iter_mut().zip(&basis[i]) {
                        *x -= d * q;
                    }
                }
            }
            h[j + 1][j] = norm(&v);
            if !h[j + 1][j].is_finite() {
                return Err(Error::Numerical("tetra GMRES Arnoldi"));
            }
            let breakdown = h[j + 1][j] <= 1e-30;
            if !breakdown {
                basis.push(v.iter().map(|x| x / h[j + 1][j]).collect());
            }
            for i in 0..j {
                let x = cs[i] * h[i][j] + sn[i] * h[i + 1][j];
                h[i + 1][j] = -sn[i] * h[i][j] + cs[i] * h[i + 1][j];
                h[i][j] = x;
            }
            let r = h[j][j].hypot(h[j + 1][j]);
            if !r.is_finite() || r == 0. {
                return Err(Error::Numerical("tetra GMRES rotation"));
            }
            cs[j] = h[j][j] / r;
            sn[j] = h[j + 1][j] / r;
            h[j][j] = r;
            h[j + 1][j] = 0.;
            g[j + 1] = -sn[j] * g[j];
            g[j] *= cs[j];
            used = j + 1;
            count += 1;
            if breakdown || g[j + 1].abs() <= opts.relative_residual_tolerance * beta {
                break;
            }
        }
        let mut y = vec![0.; used];
        for i in (0..used).rev() {
            let mut value = g[i];
            for (j, &v) in y.iter().enumerate().take(used).skip(i + 1) {
                value -= h[i][j] * v;
            }
            y[i] = value / h[i][i];
        }
        finite(&y)?;
        for i in 0..used {
            for (v, q) in x.iter_mut().zip(&basis[i]) {
                *v += y[i] * q;
            }
        }
        finite(&x)?;
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn initial_guess_is_checked_and_keeps_true_residual_gate() {
        let a = Csr {
            offsets: vec![0, 2, 4],
            columns: vec![0, 1, 0, 1],
            values: vec![4., 1., 1., 3.],
        };
        let b = [6., 7.];
        let options = SparseOptions::default();
        let cold = solve(&a, &b, options, &|| false).unwrap();
        let warm = solve_with_initial(&a, &b, options, Some(&[1., 2.]), &|| false).unwrap();
        assert_eq!(warm.iterations, 0);
        assert!(cold.iterations > 0);
        assert!(a.residual(&warm.values, &b, &|| false).unwrap() < 1e-12);
        assert!(
            warm.values
                .iter()
                .zip(&cold.values)
                .all(|(a, b)| (a - b).abs() < 1e-10)
        );
        assert!(matches!(
            solve_with_initial(&a, &b, options, Some(&[1.]), &|| false),
            Err(Error::InvalidInput("tetra sparse initial guess"))
        ));
        assert!(matches!(
            solve_with_initial(&a, &b, options, Some(&[f64::NAN, 0.]), &|| false),
            Err(Error::InvalidInput("tetra sparse initial guess"))
        ));
        assert!(matches!(
            solve_with_initial(&a, &b, options, Some(&[1., 2.]), &|| true),
            Err(Error::Cancelled)
        ));
        let zero = solve_with_initial(&a, &[0., 0.], options, Some(&[9., 9.]), &|| false).unwrap();
        assert_eq!(zero.values, vec![0., 0.]);
    }

    #[test]
    fn bounded_dense_fallback_solves_stagnated_and_pivoted_systems() {
        let a = Csr {
            offsets: vec![0, 2, 4, 6],
            columns: vec![0, 1, 1, 2, 0, 2],
            values: vec![4., 1., 4., 1., 1., 4.],
        };
        let b = [2., -1., 4.];
        let limited = SparseOptions {
            maximum_iterations: 1,
            ..Default::default()
        };
        assert_eq!(
            solve(&a, &b, limited, &|| false).err(),
            Some(Error::ResourceLimit("tetra GMRES iterations"))
        );
        let enabled = SparseOptions {
            maximum_dense_fallback_dimension: 3,
            ..limited
        };
        let result = solve(&a, &b, enabled, &|| false).unwrap();
        assert!(result.dense_fallback);
        assert!(result.coefficient_visits >= 2 * 3 * 3 * 3 + 4 * 3 * 3);
        let mut work = Work { remaining: 100 };
        let ax = multiply(&a, &result.values, &mut work, &|| false).unwrap();
        assert!(norm(&ax.iter().zip(b).map(|(x, y)| x - y).collect::<Vec<_>>()) < 1e-11 * norm(&b));
        let too_small = SparseOptions {
            maximum_dense_fallback_dimension: 2,
            ..limited
        };
        assert_eq!(
            solve(&a, &b, too_small, &|| false).err(),
            Some(Error::ResourceLimit("tetra GMRES iterations"))
        );

        let pivot = Csr {
            offsets: vec![0, 2, 4],
            columns: vec![0, 1, 0, 1],
            values: vec![0., 1., 1., 1.],
        };
        let result = solve(
            &pivot,
            &[1., 2.],
            SparseOptions {
                maximum_dense_fallback_dimension: 2,
                ..Default::default()
            },
            &|| false,
        )
        .unwrap();
        assert!(result.dense_fallback);
        assert!((result.values[0] - 1.).abs() < 1e-14 && (result.values[1] - 1.).abs() < 1e-14);
        let singular = Csr {
            values: vec![0., 1., 0., 0.],
            ..pivot.clone()
        };
        assert_eq!(
            solve(
                &singular,
                &[1., 2.],
                SparseOptions {
                    maximum_dense_fallback_dimension: 2,
                    ..Default::default()
                },
                &|| false
            )
            .err(),
            Some(Error::Numerical("tetra dense fallback singular"))
        );
        assert_eq!(
            solve(
                &pivot,
                &[f64::MAX, 1.],
                SparseOptions {
                    maximum_dense_fallback_dimension: 2,
                    ..Default::default()
                },
                &|| false,
            )
            .err(),
            Some(Error::Numerical("tetra GMRES rhs norm"))
        );
        assert_eq!(
            solve(
                &pivot,
                &[1., 2.],
                SparseOptions {
                    maximum_dense_fallback_dimension: 2,
                    maximum_work: 4,
                    ..Default::default()
                },
                &|| false
            )
            .err(),
            Some(Error::ResourceLimit("tetra sparse work"))
        );
        assert_eq!(
            solve(
                &pivot,
                &[1., 2.],
                SparseOptions {
                    maximum_dense_fallback_dimension: 513,
                    ..Default::default()
                },
                &|| false
            )
            .err(),
            Some(Error::InvalidInput("tetra sparse limits"))
        );
        let stagnant = Csr {
            offsets: vec![0, 2, 4, 6],
            columns: vec![0, 1, 1, 2, 0, 2],
            values: vec![1., 4., 1., 4., 4., 1.],
        };
        let result = solve(
            &stagnant,
            &[1., 1., 1.],
            SparseOptions {
                maximum_iterations: 1000,
                restart: 1,
                maximum_dense_fallback_dimension: 3,
                ..Default::default()
            },
            &|| false,
        )
        .unwrap();
        assert!(result.dense_fallback && result.iterations >= 256 && result.iterations < 1000);
        let mut work = Work { remaining: 100 };
        let ax = multiply(&stagnant, &result.values, &mut work, &|| false).unwrap();
        assert!(norm(&ax.iter().map(|x| x - 1.).collect::<Vec<_>>()) < 1e-11);
    }
    #[test]
    fn dense_refinement_meets_true_residual_and_charges_work() {
        let a = Csr {
            offsets: vec![0, 4, 8, 12, 16],
            columns: (0..4).cycle().take(16).collect(),
            values: vec![
                0.8667066064042536,
                -0.867771728834031,
                0.44126745194255723,
                0.4404747981766587,
                -0.4367739997975407,
                -0.8804612410629453,
                0.1292616990996812,
                -0.061420878889700804,
                0.32024089587863575,
                0.04032190285638063,
                -0.3207752086784575,
                0.26357490721325155,
                -0.6865000062093605,
                -0.4219310187836788,
                -0.745905691173815,
                0.6141420060834577,
            ],
        };
        let b = [
            0.13293538155636536,
            -0.5348818146320441,
            -0.8715279376467354,
            0.7873137969464593,
        ];
        let opts = SparseOptions {
            maximum_work: 10_000,
            relative_residual_tolerance: 5e-16,
            ..Default::default()
        };
        let mut work = Work {
            remaining: opts.maximum_work,
        };
        let result = dense_fallback(&a, &b, opts, &mut work, 0, &|| false).unwrap();
        // The direct factorization and first residual require 208 units; one
        // correction and the checked residual require at least 48 more.
        assert!(result.coefficient_visits >= 256);
        let mut check_work = Work { remaining: 100 };
        let ax = multiply(&a, &result.values, &mut check_work, &|| false).unwrap();
        let residual = norm(
            &b.iter()
                .zip(ax)
                .map(|(v, product)| v - product)
                .collect::<Vec<_>>(),
        );
        assert!(residual <= opts.relative_residual_tolerance * norm(&b));
        let mut limited_work = Work { remaining: 208 };
        assert_eq!(
            dense_fallback(&a, &b, opts, &mut limited_work, 0, &|| false).err(),
            Some(Error::ResourceLimit("tetra sparse work"))
        );
    }
    #[test]
    fn nonsymmetric_linear_system_and_resource_guards() {
        let a = Csr {
            offsets: vec![0, 2, 5, 7],
            columns: vec![0, 1, 0, 1, 2, 1, 2],
            values: vec![4., 1., 2., 3., 1., 1., 2.],
        };
        let b = [2., -1., 4.];
        let solved = solve(&a, &b, SparseOptions::default(), &|| false).unwrap();
        for (actual, expected) in solved.values.iter().zip([1., -2., 3.]) {
            assert!((actual - expected).abs() < 1e-11);
        }
        assert!(matches!(
            solve(
                &a,
                &b,
                SparseOptions {
                    maximum_work: 1,
                    ..Default::default()
                },
                &|| false
            ),
            Err(Error::ResourceLimit(_))
        ));
        assert!(matches!(
            solve(
                &a,
                &b,
                SparseOptions {
                    maximum_iterations: 1,
                    relative_residual_tolerance: 1e-30,
                    ..Default::default()
                },
                &|| false
            ),
            Err(Error::ResourceLimit(_))
        ));
        assert!(matches!(
            solve(
                &a,
                &b,
                SparseOptions {
                    minimum_ilu_pivot: 5.,
                    ..Default::default()
                },
                &|| false
            ),
            Err(Error::Numerical(_))
        ));
        assert!(matches!(
            solve(&a, &b, SparseOptions::default(), &|| true),
            Err(Error::Cancelled)
        ));
    }
}
