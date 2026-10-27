//! Work-conjugate reference-surface transfer for explicitly supplied mappings.
//!
//! Geometry and kinematic vectors are SI metres (or metres per second), and
//! transferred vectors are already-integrated forces in newtons acting on the
//! structure. The caller owns quadrature, sign, surface membership and mapping
//! provenance. This component is not a moving-mesh or FSI solver.

use hemo_core::{Error, Result};

const MAX_POINTS: usize = 1_000_000;
const WEIGHT_TOLERANCE: f64 = 1e-12;
const MIN_RELATIVE_AREA: f64 = 1e-12;

/// One sample point expressed on a caller-identified structural triangle.
#[derive(Debug, Clone, Copy)]
pub struct SurfacePoint {
    pub structural_vertices: [usize; 3],
    pub weights: [f64; 3],
}

/// Immutable interpolation and transpose-force operator in a fixed reference frame.
#[derive(Debug, Clone)]
pub struct SurfaceTransfer {
    structural_count: usize,
    rows: Vec<SurfacePoint>,
    maximum_reference_gap_m: f64,
}

impl SurfaceTransfer {
    /// Validate caller-supplied correspondence. `tolerance_m` bounds each
    /// sample's distance from its interpolated structural reference position.
    /// Indices alone do not establish that the triangle is an actual surface face.
    pub fn new(
        structural_positions_m: &[[f64; 3]],
        sample_positions_m: &[[f64; 3]],
        rows: &[SurfacePoint],
        tolerance_m: f64,
    ) -> Result<Self> {
        if structural_positions_m.len() > MAX_POINTS || sample_positions_m.len() > MAX_POINTS {
            return Err(Error::ResourceLimit("surface transfer size"));
        }
        if structural_positions_m.is_empty()
            || sample_positions_m.is_empty()
            || rows.len() != sample_positions_m.len()
            || !tolerance_m.is_finite()
            || tolerance_m < 0.
            || structural_positions_m
                .iter()
                .flatten()
                .any(|v| !v.is_finite())
            || sample_positions_m.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("surface transfer geometry"));
        }
        let mut checked = Vec::with_capacity(rows.len());
        let mut maximum_gap: f64 = 0.;
        for (row, sample) in rows.iter().zip(sample_positions_m) {
            let [a, b, c] = row.structural_vertices;
            if a >= structural_positions_m.len()
                || b >= structural_positions_m.len()
                || c >= structural_positions_m.len()
                || a == b
                || b == c
                || a == c
                || row
                    .weights
                    .iter()
                    .any(|v| !v.is_finite() || *v < 0. || *v > 1.)
            {
                return Err(Error::InvalidInput("surface transfer row"));
            }
            let sum: f64 = row.weights.iter().sum();
            if !sum.is_finite() || (sum - 1.).abs() > WEIGHT_TOLERANCE {
                return Err(Error::InvalidInput("surface transfer weights"));
            }
            let weights = row.weights.map(|v| v / sum);
            let p = structural_positions_m[a];
            let e1 = difference(structural_positions_m[b], p)?;
            let e2 = difference(structural_positions_m[c], p)?;
            let scale = e1.iter().chain(&e2).fold(0f64, |x, y| x.max(y.abs()));
            if scale == 0. {
                return Err(Error::InvalidInput("degenerate surface triangle"));
            }
            let u = e1.map(|x| x / scale);
            let v = e2.map(|x| x / scale);
            let cross = [
                u[1] * v[2] - u[2] * v[1],
                u[2] * v[0] - u[0] * v[2],
                u[0] * v[1] - u[1] * v[0],
            ];
            if norm(cross) <= MIN_RELATIVE_AREA {
                return Err(Error::InvalidInput("degenerate surface triangle"));
            }
            let mut mapped = [0.; 3];
            for i in 0..3 {
                mapped[i] = p[i] + weights[1] * e1[i] + weights[2] * e2[i];
            }
            let gap = norm(difference(*sample, mapped)?);
            if !gap.is_finite() || gap > tolerance_m {
                return Err(Error::InvalidInput("surface transfer reference gap"));
            }
            maximum_gap = maximum_gap.max(gap);
            checked.push(SurfacePoint {
                structural_vertices: row.structural_vertices,
                weights,
            });
        }
        Ok(Self {
            structural_count: structural_positions_m.len(),
            rows: checked,
            maximum_reference_gap_m: maximum_gap,
        })
    }

    /// Maximum measured sample-to-interpolated reference-position gap in metres.
    pub fn maximum_reference_gap_m(&self) -> f64 {
        self.maximum_reference_gap_m
    }

    /// Map structural kinematic vectors to samples with the fixed operator `H`.
    pub fn interpolate(&self, structural: &[[f64; 3]]) -> Result<Vec<[f64; 3]>> {
        validate_vectors(structural, self.structural_count)?;
        let mut result = Vec::with_capacity(self.rows.len());
        for row in &self.rows {
            let mut value = [0.; 3];
            for (&index, &weight) in row.structural_vertices.iter().zip(&row.weights) {
                for (out, component) in value.iter_mut().zip(structural[index]) {
                    *out += weight * component;
                }
            }
            if value.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("surface interpolation overflow"));
            }
            result.push(value);
        }
        Ok(result)
    }

    /// Map already-integrated sample forces acting on the structure using `Hᵀ`.
    /// For forces exerted on the fluid, the caller must reverse the sign first.
    pub fn distribute_forces(&self, sample_forces_n: &[[f64; 3]]) -> Result<Vec<[f64; 3]>> {
        validate_vectors(sample_forces_n, self.rows.len())?;
        let mut result = vec![[0.; 3]; self.structural_count];
        for (row, force) in self.rows.iter().zip(sample_forces_n) {
            for (&index, &weight) in row.structural_vertices.iter().zip(&row.weights) {
                for (out, component) in result[index].iter_mut().zip(force) {
                    *out += weight * component;
                    if !out.is_finite() {
                        return Err(Error::Numerical("surface force accumulation overflow"));
                    }
                }
            }
        }
        Ok(result)
    }
}

fn validate_vectors(vectors: &[[f64; 3]], expected: usize) -> Result<()> {
    if vectors.len() != expected || vectors.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::InvalidInput("surface transfer vector field"));
    }
    Ok(())
}

fn difference(a: [f64; 3], b: [f64; 3]) -> Result<[f64; 3]> {
    let result = std::array::from_fn(|i| a[i] - b[i]);
    if result.iter().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("surface geometry overflow"));
    }
    Ok(result)
}

fn norm(v: [f64; 3]) -> f64 {
    v[0].hypot(v[1]).hypot(v[2])
}
