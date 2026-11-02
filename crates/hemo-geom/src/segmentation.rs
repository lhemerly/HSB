//! Affine scalar volumes, seeded intensity segmentation and marching tetrahedra.
//! Thresholds and seeds must be supplied explicitly. This is not a trained
//! anatomical classifier and does not infer vessel labels or clinical suitability.
use crate::{HalfEdgeMesh, Point3, TriangleMesh, Vector3};
use hemo_core::{Error, Result};
use nalgebra::Matrix3;
use std::collections::HashMap;
use zeroize::Zeroizing;

#[derive(Debug, Clone, Copy)]
pub struct GridGeometry {
    dimensions: [usize; 3],
    origin_m: Point3<f64>,
    axes_m: [Vector3<f64>; 3],
    count: usize,
}
impl GridGeometry {
    /// Voxel centers are origin + x*axis[0] + y*axis[1] + z*axis[2].
    /// Axes need not be orthogonal: regular scanner gantry tilt is preserved.
    pub fn new(
        dimensions: [usize; 3],
        origin_m: Point3<f64>,
        axes_m: [Vector3<f64>; 3],
    ) -> Result<Self> {
        let count = dimensions
            .iter()
            .try_fold(1usize, |n, &d| n.checked_mul(d))
            .ok_or(Error::ResourceLimit("volume dimensions"))?;
        if count == 0 {
            return Err(Error::InvalidInput("empty volume"));
        }
        if axes_m
            .iter()
            .any(|a| a.iter().any(|v| !v.is_finite()) || a.norm() < 1e-12 || a.norm() > 1e3)
        {
            return Err(Error::InvalidInput("invalid voxel axes"));
        }
        let relative_determinant = Matrix3::from_columns(&axes_m).determinant().abs()
            / axes_m.iter().map(Vector3::norm).product::<f64>();
        if relative_determinant < 1e-10 {
            return Err(Error::InvalidInput("singular voxel affine"));
        }
        let result = Self {
            dimensions,
            origin_m,
            axes_m,
            count,
        };
        for bits in 0..8 {
            let p = result.position_unchecked(std::array::from_fn(|a| {
                if bits & (1 << a) == 0 {
                    0.0
                } else {
                    (dimensions[a] - 1) as f64
                }
            }));
            validate_position(p)?;
        }
        Ok(result)
    }
    pub fn dimensions(&self) -> [usize; 3] {
        self.dimensions
    }
    pub fn origin_m(&self) -> Point3<f64> {
        self.origin_m
    }
    pub fn axes_m(&self) -> [Vector3<f64>; 3] {
        self.axes_m
    }
    pub fn voxel_count(&self) -> usize {
        self.count
    }
    pub fn voxel_position(&self, index: [usize; 3]) -> Result<Point3<f64>> {
        self.linear(index)?;
        Ok(self.position_unchecked(index.map(|v| v as f64)))
    }
    fn position_unchecked(&self, p: [f64; 3]) -> Point3<f64> {
        self.origin_m + self.axes_m[0] * p[0] + self.axes_m[1] * p[1] + self.axes_m[2] * p[2]
    }
    fn linear(&self, p: [usize; 3]) -> Result<usize> {
        if (0..3).any(|a| p[a] >= self.dimensions[a]) {
            return Err(Error::InvalidInput("voxel index out of bounds"));
        }
        Ok(p[0] + self.dimensions[0] * (p[1] + self.dimensions[1] * p[2]))
    }
    fn coordinate(&self, index: usize) -> [usize; 3] {
        [
            index % self.dimensions[0],
            index / self.dimensions[0] % self.dimensions[1],
            index / (self.dimensions[0] * self.dimensions[1]),
        ]
    }
}

#[derive(Clone, Copy)]
enum Samples<'a> {
    Scalar(&'a [f32]),
    Mask(&'a [u8]),
}

/// Validated borrowed volume, x fastest. No IO, metadata or storage dependency.
#[derive(Clone, Copy)]
pub struct ScalarGrid<'a> {
    geometry: GridGeometry,
    samples: Samples<'a>,
}
impl<'a> ScalarGrid<'a> {
    pub fn new(geometry: GridGeometry, values: &'a [f32]) -> Result<Self> {
        if values.len() != geometry.count || values.iter().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput("invalid scalar volume samples"));
        }
        Ok(Self {
            geometry,
            samples: Samples::Scalar(values),
        })
    }
    pub fn geometry(&self) -> &GridGeometry {
        &self.geometry
    }
    pub fn value(&self, index: [usize; 3]) -> Result<f64> {
        Ok(self.at(self.geometry.linear(index)?))
    }
    fn at(&self, index: usize) -> f64 {
        match self.samples {
            Samples::Scalar(v) => v[index] as f64,
            Samples::Mask(v) => v[index] as f64,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub enum Connectivity {
    Faces6,
    Full26,
}

#[derive(Debug, Clone)]
pub struct ThresholdOptions {
    pub lower: f32,
    pub upper: f32,
    /// Multiple seeds explicitly select the union of their connected components.
    pub seeds: Vec<[usize; 3]>,
    pub connectivity: Connectivity,
    pub max_selected_voxels: usize,
}

pub struct BinaryMask {
    geometry: GridGeometry,
    values: Zeroizing<Vec<u8>>,
    selected: usize,
}
impl BinaryMask {
    pub fn geometry(&self) -> &GridGeometry {
        &self.geometry
    }
    pub fn values(&self) -> &[u8] {
        &self.values
    }
    pub fn selected_voxels(&self) -> usize {
        self.selected
    }
    pub fn grid(&self) -> ScalarGrid<'_> {
        ScalarGrid {
            geometry: self.geometry,
            samples: Samples::Mask(&self.values),
        }
    }
}

pub trait VolumeSegmenter: Send + Sync {
    fn segment(&self, grid: ScalarGrid<'_>, options: &ThresholdOptions) -> Result<BinaryMask>;
}
pub struct SeededThreshold;
impl VolumeSegmenter for SeededThreshold {
    fn segment(&self, grid: ScalarGrid<'_>, options: &ThresholdOptions) -> Result<BinaryMask> {
        if !options.lower.is_finite()
            || !options.upper.is_finite()
            || options.lower > options.upper
            || options.seeds.is_empty()
        {
            return Err(Error::InvalidInput(
                "invalid segmentation threshold or seeds",
            ));
        }
        if options.seeds.len() > 10_000 {
            return Err(Error::ResourceLimit("segmentation seed count"));
        }
        let accepts = |i| (options.lower as f64..=options.upper as f64).contains(&grid.at(i));
        // Validate every seed before allocating a mask or beginning a traversal.
        for &seed in &options.seeds {
            if !accepts(grid.geometry.linear(seed)?) {
                return Err(Error::InvalidInput(
                    "segmentation seed is outside threshold",
                ));
            }
        }
        let mut mask = BinaryMask {
            geometry: grid.geometry,
            values: Zeroizing::new(vec![0; grid.geometry.count]),
            selected: 0,
        };
        let mut stack = Zeroizing::new(Vec::new());
        let select = |i: usize, mask: &mut BinaryMask, stack: &mut Vec<usize>| -> Result<()> {
            if mask.values[i] == 0 && accepts(i) {
                if mask.selected == options.max_selected_voxels {
                    return Err(Error::ResourceLimit("segmentation selected voxel count"));
                }
                mask.values[i] = 1;
                mask.selected += 1;
                stack.push(i);
            }
            Ok(())
        };
        for &seed in &options.seeds {
            select(grid.geometry.linear(seed)?, &mut mask, &mut stack)?;
        }
        while let Some(i) = stack.pop() {
            let p = grid.geometry.coordinate(i);
            for dz in -1isize..=1 {
                for dy in -1isize..=1 {
                    for dx in -1isize..=1 {
                        let steps = dx.unsigned_abs() + dy.unsigned_abs() + dz.unsigned_abs();
                        if steps == 0
                            || (matches!(options.connectivity, Connectivity::Faces6) && steps != 1)
                        {
                            continue;
                        }
                        let next = [
                            p[0].checked_add_signed(dx),
                            p[1].checked_add_signed(dy),
                            p[2].checked_add_signed(dz),
                        ];
                        if let [Some(x), Some(y), Some(z)] = next
                            && let Ok(j) = grid.geometry.linear([x, y, z])
                        {
                            select(j, &mut mask, &mut stack)?;
                        }
                    }
                }
            }
        }
        Ok(mask)
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ExtractionLimits {
    pub cells: usize,
    pub vertices: usize,
    pub triangles: usize,
}
impl Default for ExtractionLimits {
    fn default() -> Self {
        Self {
            cells: 100_000_000,
            vertices: 5_000_000,
            triangles: 10_000_000,
        }
    }
}
impl ExtractionLimits {
    /// Remove application size caps while retaining arithmetic, index and
    /// geometric validity checks. Allocation still depends on available memory.
    pub const fn unbounded() -> Self {
        Self {
            cells: usize::MAX,
            vertices: usize::MAX,
            triangles: usize::MAX,
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct IsoOptions {
    /// Values greater than or equal to the level are inside the lumen.
    pub level: f64,
    /// Optional one-voxel outside collar. This closes field-of-view boundaries,
    /// but creates artificial surfaces which must be treated as such downstream.
    pub outside_padding: Option<f64>,
    pub limits: ExtractionLimits,
}
impl Default for IsoOptions {
    fn default() -> Self {
        Self {
            level: 0.5,
            outside_padding: Some(0.0),
            limits: ExtractionLimits::default(),
        }
    }
}

pub trait SurfaceExtractor: Send + Sync {
    fn extract(&self, grid: ScalarGrid<'_>, options: IsoOptions) -> Result<HalfEdgeMesh>;
}
pub struct MarchingTetrahedra;

/// Numeric region provenance for each triangle, in surface triangle order.
/// `None` means that the generating tetrahedron has mixed exterior labels or
/// synthetic padding. Labels are caller data, never anatomical names.
pub struct LabelledSurface {
    pub surface: HalfEdgeMesh,
    pub adjacent_labels: Vec<Option<i64>>,
}

#[derive(Clone, Copy)]
struct Sample {
    id: usize,
    p: Point3<f64>,
    value: f64,
    label: Option<i64>,
}

struct Builder {
    vertices: Vec<Point3<f64>>,
    triangles: Vec<[u32; 3]>,
    edges: HashMap<(usize, usize), u32>,
    options: IsoOptions,
    record_labels: bool,
    adjacent_labels: Vec<Option<i64>>,
}
impl Builder {
    fn intersection(&mut self, a: Sample, b: Sample) -> Result<u32> {
        // Very near endpoint crossings share the endpoint identity too. Without
        // this, roundoff near an exact isovalue creates coincident vertices and
        // zero-area slivers. The displacement is at most 1e-12 of an edge.
        let fraction = (self.options.level - a.value) / (b.value - a.value);
        let key = if fraction <= 1e-12 {
            (a.id, a.id)
        } else if fraction >= 1.0 - 1e-12 {
            (b.id, b.id)
        } else {
            (a.id.min(b.id), a.id.max(b.id))
        };
        if let Some(&id) = self.edges.get(&key) {
            return Ok(id);
        }
        if self.vertices.len() >= self.options.limits.vertices {
            return Err(Error::ResourceLimit("isosurface vertex count"));
        }
        let p = if key == (a.id, a.id) {
            a.p
        } else if key == (b.id, b.id) {
            b.p
        } else {
            a.p + (b.p - a.p) * fraction
        };
        validate_position(p)?;
        let id = u32::try_from(self.vertices.len())
            .map_err(|_| Error::InvalidInput("mesh vertex index exceeds u32 representation"))?;
        self.vertices.push(p);
        self.edges.insert(key, id);
        Ok(id)
    }
    fn triangle(
        &mut self,
        mut t: [u32; 3],
        outward: Vector3<f64>,
        adjacent: Option<i64>,
    ) -> Result<()> {
        let [a, b, c] = t.map(|v| self.vertices[v as usize]);
        let normal = (b - a).cross(&(c - a));
        if normal.norm() <= 1e-12 * (b - a).norm() * (c - a).norm() {
            return Ok(());
        }
        if normal.dot(&outward) < 0.0 {
            t.swap(1, 2);
        }
        if self.triangles.len() >= self.options.limits.triangles {
            return Err(Error::ResourceLimit("isosurface triangle count"));
        }
        self.triangles.push(t);
        if self.record_labels {
            self.adjacent_labels.push(adjacent);
        }
        Ok(())
    }
    fn tetra(&mut self, samples: [Sample; 4]) -> Result<()> {
        let mut inside = [samples[0]; 4];
        let mut outside = inside;
        let (mut ni, mut no) = (0, 0);
        for s in samples {
            if s.value >= self.options.level {
                inside[ni] = s;
                ni += 1;
            } else {
                outside[no] = s;
                no += 1;
            }
        }
        let (inside, outside) = (&inside[..ni], &outside[..no]);
        if inside.is_empty() || outside.is_empty() {
            return Ok(());
        }
        let centroid =
            |s: &[Sample]| s.iter().map(|s| s.p.coords).sum::<Vector3<f64>>() / s.len() as f64;
        let outward = centroid(outside) - centroid(inside);
        let adjacent = outside[0]
            .label
            .filter(|label| outside.iter().all(|s| s.label == Some(*label)));
        if inside.len() == 2 {
            let a = self.intersection(inside[0], outside[0])?;
            let b = self.intersection(inside[0], outside[1])?;
            let c = self.intersection(inside[1], outside[1])?;
            let d = self.intersection(inside[1], outside[0])?;
            self.triangle([a, b, c], outward, adjacent)?;
            self.triangle([a, c, d], outward, adjacent)?;
        } else {
            let (one, three) = if inside.len() == 1 {
                (inside[0], outside)
            } else {
                (outside[0], inside)
            };
            let triangle = [
                self.intersection(one, three[0])?,
                self.intersection(one, three[1])?,
                self.intersection(one, three[2])?,
            ];
            self.triangle(triangle, outward, adjacent)?;
        }
        Ok(())
    }
    fn finish(self) -> Result<LabelledSurface> {
        if self.triangles.is_empty() {
            return Err(Error::InvalidInput("isovalue produces no surface"));
        }
        // Exact-level contacts can leave unused intersection vertices.
        let mut remap = vec![u32::MAX; self.vertices.len()];
        let mut vertices = Vec::new();
        let mut triangles = self.triangles;
        for t in &mut triangles {
            for index in t {
                let old = *index as usize;
                if remap[old] == u32::MAX {
                    remap[old] = vertices.len() as u32;
                    vertices.push(self.vertices[old]);
                }
                *index = remap[old];
            }
        }
        let surface = HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles)?)?;
        if self.options.outside_padding.is_some() && !surface.is_closed() {
            return Err(Error::Numerical("padded isosurface is not closed"));
        }
        Ok(LabelledSurface {
            surface,
            adjacent_labels: self.adjacent_labels,
        })
    }
}
impl SurfaceExtractor for MarchingTetrahedra {
    fn extract(&self, grid: ScalarGrid<'_>, options: IsoOptions) -> Result<HalfEdgeMesh> {
        Ok(self.extract_inner(grid, options, None)?.surface)
    }
}

impl MarchingTetrahedra {
    /// Preserve uniform exterior-region labels while extracting the exact same
    /// binary selected-label isosurface. Mixed exterior stencils stay unknown.
    pub fn extract_labels(
        &self,
        geometry: GridGeometry,
        labels: &[i64],
        selected: i64,
        limits: ExtractionLimits,
    ) -> Result<LabelledSurface> {
        if selected <= 0 || labels.len() != geometry.voxel_count() {
            return Err(Error::InvalidInput("invalid selected-label volume"));
        }
        let mask = Zeroizing::new(
            labels
                .iter()
                .map(|&v| u8::from(v == selected))
                .collect::<Vec<_>>(),
        );
        self.extract_inner(
            ScalarGrid {
                geometry,
                samples: Samples::Mask(&mask),
            },
            IsoOptions {
                limits,
                ..IsoOptions::default()
            },
            Some(labels),
        )
    }

    fn extract_inner(
        &self,
        grid: ScalarGrid<'_>,
        options: IsoOptions,
        labels: Option<&[i64]>,
    ) -> Result<LabelledSurface> {
        if !options.level.is_finite()
            || options.level.abs() > f32::MAX as f64
            || options
                .outside_padding
                .is_some_and(|v| !v.is_finite() || v.abs() > f32::MAX as f64 || v >= options.level)
        {
            return Err(Error::InvalidInput("invalid isovalue or outside padding"));
        }
        let padding = usize::from(options.outside_padding.is_some());
        let dimensions = grid.geometry.dimensions.map(|d| d + 2 * padding);
        if dimensions.contains(&1) {
            return Err(Error::InvalidInput(
                "surface extraction requires three-dimensional cells",
            ));
        }
        let cells = dimensions
            .iter()
            .try_fold(1usize, |n, d| n.checked_mul(d - 1))
            .ok_or(Error::ResourceLimit("isosurface cell count"))?;
        if cells > options.limits.cells {
            return Err(Error::ResourceLimit("isosurface cell count"));
        }
        for bits in 0..8 {
            let p = std::array::from_fn(|a| {
                if bits & (1 << a) == 0 {
                    -(padding as f64)
                } else {
                    (dimensions[a] - 1 - padding) as f64
                }
            });
            validate_position(grid.geometry.position_unchecked(p))?;
        }
        let sample = |p: [usize; 3]| {
            let original = p.map(|v| v.checked_sub(padding));
            let label = if let [Some(x), Some(y), Some(z)] = original {
                grid.geometry
                    .linear([x, y, z])
                    .ok()
                    .and_then(|i| labels.map(|v| v[i]))
            } else {
                None
            };
            let value = if let [Some(x), Some(y), Some(z)] = original {
                match grid.geometry.linear([x, y, z]) {
                    Ok(i) => grid.at(i),
                    Err(_) => options.outside_padding.expect("collar sample"),
                }
            } else {
                options.outside_padding.expect("collar sample")
            };
            Sample {
                id: p[0] + dimensions[0] * (p[1] + dimensions[1] * p[2]),
                p: grid
                    .geometry
                    .position_unchecked(p.map(|v| v as f64 - padding as f64)),
                value,
                label,
            }
        };
        let mut builder = Builder {
            vertices: Vec::new(),
            triangles: Vec::new(),
            edges: HashMap::new(),
            options,
            record_labels: labels.is_some(),
            adjacent_labels: Vec::new(),
        };
        // One fixed body diagonal on every cube gives matching face diagonals
        // on neighboring cubes, including tilted and reflected world affines.
        const TETRA: [[usize; 4]; 6] = [
            [0, 1, 3, 7],
            [0, 3, 2, 7],
            [0, 2, 6, 7],
            [0, 6, 4, 7],
            [0, 4, 5, 7],
            [0, 5, 1, 7],
        ];
        for z in 0..dimensions[2] - 1 {
            for y in 0..dimensions[1] - 1 {
                for x in 0..dimensions[0] - 1 {
                    let samples: [Sample; 8] = std::array::from_fn(|i| {
                        sample([x + (i & 1), y + ((i >> 1) & 1), z + ((i >> 2) & 1)])
                    });
                    if samples.iter().all(|s| s.value >= options.level)
                        || samples.iter().all(|s| s.value < options.level)
                    {
                        continue;
                    }
                    for t in TETRA {
                        builder.tetra(t.map(|i| samples[i]))?;
                    }
                }
            }
        }
        builder.finish()
    }
}

fn validate_position(p: Point3<f64>) -> Result<()> {
    if p.iter().any(|v| !v.is_finite() || v.abs() > 1e6) {
        return Err(Error::InvalidInput("invalid volume coordinates"));
    }
    Ok(())
}
