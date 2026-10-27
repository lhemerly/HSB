//! Bounded tetrahedral point-location at Cartesian cell centers.
//!
//! This is a geometric sampling map, not an anatomical boundary-condition or
//! fluid-solver model. Nonadjacent mesh intersections are only sampled.
use crate::{Point3, volume::TetrahedralMesh};
use hemo_core::{Error, Result};

#[derive(Debug, Clone, Copy)]
pub struct Grid {
    /// Coordinates of the minimum cell corner, in metres.
    pub origin_m: [f64; 3],
    pub spacing_m: f64,
    pub dimensions: [usize; 3],
}
#[derive(Debug, Clone, Copy)]
pub struct Options {
    /// Dimensionless tolerance for each tetrahedral barycentric coordinate.
    pub barycentric_tolerance: f64,
    pub maximum_voxels: usize,
    pub maximum_tetrahedra: usize,
    pub maximum_candidate_tests: usize,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            barycentric_tolerance: 1e-10,
            maximum_voxels: 1_000_000,
            maximum_tetrahedra: 5_000_000,
            maximum_candidate_tests: 50_000_000,
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct Sample {
    pub cell_index: usize,
    pub barycentric: [f64; 4],
}
#[derive(Debug)]
pub struct VoxelMap<'a> {
    mesh: &'a TetrahedralMesh,
    grid: Grid,
    mask: Vec<u8>,
    samples: Vec<Option<Sample>>,
    pub candidate_tests: usize,
    pub ambiguous_centers: usize,
    pub source_volume_m3: f64,
    pub sampled_volume_m3: f64,
    /// Counts in x-min, x-max, y-min, y-max, z-min, z-max order.
    pub outer_face_fluid_counts: [usize; 6],
}
fn cancelled(f: &impl Fn() -> bool) -> Result<()> {
    if f() { Err(Error::Cancelled) } else { Ok(()) }
}
impl Grid {
    pub fn center(&self, index: [usize; 3]) -> Result<Point3<f64>> {
        if !self.spacing_m.is_finite()
            || self.spacing_m <= 0.
            || self.origin_m.iter().any(|x| !x.is_finite())
            || self.dimensions.contains(&0)
            || index.iter().zip(self.dimensions).any(|(&i, n)| i >= n)
        {
            return Err(Error::InvalidInput("voxel center index"));
        }
        let p: [f64; 3] =
            std::array::from_fn(|j| self.origin_m[j] + (index[j] as f64 + 0.5) * self.spacing_m);
        if p.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("voxel center overflow"));
        }
        Ok(Point3::new(p[0], p[1], p[2]))
    }
}
impl<'a> VoxelMap<'a> {
    pub fn build(
        mesh: &'a TetrahedralMesh,
        grid: Grid,
        options: Options,
        cancel: impl Fn() -> bool,
    ) -> Result<Self> {
        cancelled(&cancel)?;
        if grid.dimensions.contains(&0)
            || grid.dimensions.iter().any(|&x| x > 1024)
            || grid.origin_m.iter().any(|x| !x.is_finite())
            || !grid.spacing_m.is_finite()
            || grid.spacing_m <= 0.
            || !options.barycentric_tolerance.is_finite()
            || !(0. ..=1e-6).contains(&options.barycentric_tolerance)
            || options.maximum_voxels == 0
            || options.maximum_tetrahedra == 0
            || options.maximum_candidate_tests == 0
        {
            return Err(Error::InvalidInput("voxel map grid or limits"));
        }
        let count = grid
            .dimensions
            .iter()
            .try_fold(1usize, |a, &b| a.checked_mul(b))
            .filter(|&n| n <= options.maximum_voxels && n <= 10_000_000)
            .ok_or(Error::ResourceLimit("voxel map cells"))?;
        if mesh.cells().len() > options.maximum_tetrahedra {
            return Err(Error::ResourceLimit("voxel map tetrahedra"));
        }
        let cell_volume = grid.spacing_m.powi(3);
        if !cell_volume.is_finite() || cell_volume <= 0. {
            return Err(Error::Numerical("voxel map cell volume"));
        }
        for axis in 0..3 {
            let first = grid.origin_m[axis] + 0.5 * grid.spacing_m;
            let last = grid.origin_m[axis] + (grid.dimensions[axis] as f64 - 0.5) * grid.spacing_m;
            if !first.is_finite()
                || !last.is_finite()
                || first == grid.origin_m[axis]
                || (grid.dimensions[axis] > 1 && (first + grid.spacing_m <= first || last <= first))
            {
                return Err(Error::Numerical("voxel grid coordinate resolution"));
            }
        }
        let mut samples = vec![None; count];
        let mut mask = vec![0u8; count];
        let mut strict = vec![false; count];
        let mut ambiguous = vec![false; count];
        let mut tests = 0usize;
        let eps = options.barycentric_tolerance;
        let [nx, ny, _] = grid.dimensions;
        for (cell_idx, (vertices, geometry)) in
            mesh.cells().iter().zip(mesh.cell_geometry()).enumerate()
        {
            if cell_idx % 4096 == 0 {
                cancelled(&cancel)?;
            }
            let p = vertices.map(|id| mesh.vertices_m()[id as usize]);
            let mut low = [0usize; 3];
            let mut high = [0usize; 3];
            let mut outside = false;
            for j in 0..3 {
                let min = p.iter().map(|x| x[j]).fold(f64::INFINITY, f64::min);
                let max = p.iter().map(|x| x[j]).fold(f64::NEG_INFINITY, f64::max);
                let padding = 3. * eps * (max - min);
                let lo = ((min - padding - grid.origin_m[j]) / grid.spacing_m - 0.5).ceil();
                let hi = ((max + padding - grid.origin_m[j]) / grid.spacing_m - 0.5).floor();
                if !lo.is_finite() || !hi.is_finite() {
                    return Err(Error::Numerical("voxel map bounding box overflow"));
                }
                if hi < 0. || lo > (grid.dimensions[j] - 1) as f64 || lo > hi {
                    outside = true;
                    break;
                }
                low[j] = lo.max(0.) as usize;
                high[j] = hi.min((grid.dimensions[j] - 1) as f64) as usize;
            }
            if outside {
                continue;
            }
            let gradients = geometry.basis_gradients_per_meter();
            for z in low[2]..=high[2] {
                for y in low[1]..=high[1] {
                    for x in low[0]..=high[0] {
                        tests = tests
                            .checked_add(1)
                            .ok_or(Error::ResourceLimit("voxel candidate work"))?;
                        if tests > options.maximum_candidate_tests {
                            return Err(Error::ResourceLimit("voxel candidate work"));
                        }
                        if tests & 4095 == 0 {
                            cancelled(&cancel)?;
                        }
                        let point = grid.center([x, y, z])?;
                        let delta = point - p[0];
                        let mut bary = [0.; 4];
                        for k in 1..4 {
                            bary[k] = gradients[k][0] * delta.x
                                + gradients[k][1] * delta.y
                                + gradients[k][2] * delta.z;
                        }
                        bary[0] = 1. - bary[1] - bary[2] - bary[3];
                        if bary.iter().any(|v| !v.is_finite()) {
                            return Err(Error::Numerical("voxel barycentric overflow"));
                        }
                        if bary.iter().all(|&v| v >= -eps && v <= 1. + eps) {
                            let i = (z * ny + y) * nx + x;
                            let interior = bary.iter().all(|&v| v > eps);
                            if interior && strict[i] {
                                return Err(Error::InvalidInput(
                                    "overlapping tetrahedral interiors at voxel center",
                                ));
                            }
                            strict[i] |= interior;
                            if samples[i].is_some() {
                                ambiguous[i] = true;
                            } else {
                                samples[i] = Some(Sample {
                                    cell_index: cell_idx,
                                    barycentric: bary,
                                });
                                mask[i] = 1;
                            }
                        }
                    }
                }
            }
        }
        let fluid = mask.iter().filter(|&&v| v == 1).count();
        if fluid == 0 {
            return Err(Error::InvalidInput("voxel map has no fluid centers"));
        }
        let mut face_counts = [0usize; 6];
        let [nx, ny, nz] = grid.dimensions;
        for z in 0..nz {
            for y in 0..ny {
                for x in 0..nx {
                    let i = (z * ny + y) * nx + x;
                    if mask[i] == 1 {
                        for (j, on) in [
                            x == 0,
                            x + 1 == nx,
                            y == 0,
                            y + 1 == ny,
                            z == 0,
                            z + 1 == nz,
                        ]
                        .into_iter()
                        .enumerate()
                        {
                            if on {
                                face_counts[j] += 1;
                            }
                        }
                    }
                }
            }
        }
        let source_volume_m3: f64 = mesh.cell_geometry().iter().map(|c| c.volume_m3()).sum();
        let sampled_volume_m3 = fluid as f64 * cell_volume;
        if !source_volume_m3.is_finite() || !sampled_volume_m3.is_finite() {
            return Err(Error::Numerical("voxel map volume overflow"));
        }
        cancelled(&cancel)?;
        Ok(Self {
            mesh,
            grid,
            mask,
            samples,
            candidate_tests: tests,
            ambiguous_centers: ambiguous.iter().filter(|&&b| b).count(),
            source_volume_m3,
            sampled_volume_m3,
            outer_face_fluid_counts: face_counts,
        })
    }
    pub fn grid(&self) -> Grid {
        self.grid
    }
    pub fn mesh(&self) -> &'a TetrahedralMesh {
        self.mesh
    }
    pub fn mask(&self) -> &[u8] {
        &self.mask
    }
    pub fn samples(&self) -> &[Option<Sample>] {
        &self.samples
    }
    /// Interpolate finite nodal data at fluid centers; solids return `None`.
    pub fn interpolate<const N: usize>(
        &self,
        values: &[[f64; N]],
        cancel: impl Fn() -> bool,
    ) -> Result<Vec<Option<[f64; N]>>> {
        cancelled(&cancel)?;
        if N == 0
            || N > 16
            || values.len() != self.mesh.vertices_m().len()
            || values.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("voxel interpolation fields"));
        }
        let mut output = Vec::with_capacity(self.samples.len());
        for (i, sample) in self.samples.iter().enumerate() {
            if i % 4096 == 0 {
                cancelled(&cancel)?;
            }
            let value = sample.map(|s| {
                let ids = self.mesh.cells()[s.cell_index];
                std::array::from_fn(|j| {
                    (0..4)
                        .map(|k| s.barycentric[k] * values[ids[k] as usize][j])
                        .sum::<f64>()
                })
            });
            if value.is_some_and(|v| v.iter().any(|x| !x.is_finite())) {
                return Err(Error::Numerical("voxel interpolation overflow"));
            }
            output.push(value);
        }
        cancelled(&cancel)?;
        Ok(output)
    }
}
