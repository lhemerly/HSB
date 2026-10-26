//! Immutable closed-solid CSG with independently checked source-surface support.
use crate::{
    HalfEdgeMesh, Point3, SurfaceIndex, TriangleMesh, Vector3,
    embedding::validate_embedding,
    planar_remesh::{PlanarRemeshDiagnostics, PlanarRemeshOptions, improve_thin_triangles},
    surface_ops::connected_components,
};
use boolmesh::prelude::{Manifold, OpType, compute_boolean};
use hemo_core::{Error, Result};
use std::panic::{AssertUnwindSafe, catch_unwind};

#[derive(Debug, Clone, Copy)]
pub enum BooleanOperation {
    Union,
    Intersection,
    Difference,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub enum Operand {
    Left,
    Right,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize)]
pub struct SourceFace {
    pub operand: Operand,
    pub triangle: usize,
}
#[derive(Debug, Clone, Copy)]
pub struct BooleanOptions {
    pub tolerance_m: f64,
    pub maximum_input_triangles: usize,
    pub maximum_output_triangles: usize,
    /// Conservative input face-product admission score, not backend instructions.
    pub maximum_face_pairs: usize,
    pub maximum_validation_work: usize,
    /// Additional budget for planar remeshing and output revalidation after
    /// an unresolved contact. Zero disables this optional recovery.
    pub maximum_repair_work: usize,
}
impl Default for BooleanOptions {
    fn default() -> Self {
        Self {
            tolerance_m: 1e-9,
            maximum_input_triangles: 200_000,
            maximum_output_triangles: 1_000_000,
            maximum_face_pairs: 100_000_000,
            maximum_validation_work: 20_000_000,
            maximum_repair_work: 2_000_000,
        }
    }
}
#[derive(Debug, Clone, serde::Serialize)]
pub struct BooleanDiagnostics {
    pub backend: &'static str,
    pub input_triangles: [usize; 2],
    pub output_triangles: usize,
    pub input_face_product: usize,
    /// A failed initial output check conservatively charges its entire
    /// remaining budget; repaired-output validation is charged additionally.
    pub validation_work: usize,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub repair: Option<PlanarRemeshDiagnostics>,
    pub normalization_scale_m: f64,
}
pub struct BooleanResult {
    /// Empty intersections/differences are represented explicitly.
    pub surface: Option<HalfEdgeMesh>,
    /// Source face containing the output centroid and supporting its plane.
    /// Coplanar faces may be retriangulated across input triangles. This is not
    /// unique face ancestry; coincident supports prefer the left operand.
    pub sources: Vec<SourceFace>,
    pub diagnostics: BooleanDiagnostics,
}
pub trait MeshBoolean: Send + Sync {
    fn compute(
        &self,
        left: &HalfEdgeMesh,
        right: &HalfEdgeMesh,
        operation: BooleanOperation,
        options: BooleanOptions,
    ) -> Result<BooleanResult>;
}
pub struct Boolmesh;

impl MeshBoolean for Boolmesh {
    fn compute(
        &self,
        left: &HalfEdgeMesh,
        right: &HalfEdgeMesh,
        operation: BooleanOperation,
        options: BooleanOptions,
    ) -> Result<BooleanResult> {
        if !options.tolerance_m.is_finite()
            || options.tolerance_m <= 0.0
            || options.maximum_input_triangles == 0
            || options.maximum_output_triangles == 0
            || options.maximum_face_pairs == 0
            || options.maximum_validation_work == 0
        {
            return Err(Error::InvalidInput("boolean controls"));
        }
        let counts = [
            left.mesh().triangles().len(),
            right.mesh().triangles().len(),
        ];
        let pairs = counts[0]
            .checked_mul(counts[1])
            .ok_or(Error::ResourceLimit("boolean face product"))?;
        if counts
            .iter()
            .any(|&c| c > options.maximum_input_triangles.min(10_000_000))
            || pairs > options.maximum_face_pairs
        {
            return Err(Error::ResourceLimit("boolean input admission"));
        }
        let mut work = 0;
        for surface in [left, right] {
            work += validate_solid(
                surface,
                options.tolerance_m,
                options.maximum_validation_work.saturating_sub(work),
            )?;
        }
        let mut lo = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut hi = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for p in left.mesh().vertices().iter().chain(right.mesh().vertices()) {
            for i in 0..3 {
                lo[i] = lo[i].min(p[i]);
                hi[i] = hi[i].max(p[i]);
            }
        }
        let origin = lo + (hi - lo) * 0.5;
        let scale = (hi - lo).max();
        if !scale.is_finite()
            || scale <= 0.0
            || options.tolerance_m < 16.0 * boolmesh::K_PRECISION * scale
        {
            return Err(Error::InvalidInput(
                "boolean tolerance below backend precision",
            ));
        }
        let convert = |s: &HalfEdgeMesh| -> Result<Manifold> {
            let positions = s
                .mesh()
                .vertices()
                .iter()
                .flat_map(|p| {
                    let q = (p - origin) / scale;
                    [q.x, q.y, q.z]
                })
                .collect::<Vec<_>>();
            let indices = s
                .mesh()
                .triangles()
                .iter()
                .flat_map(|t| t.map(|v| v as usize))
                .collect::<Vec<_>>();
            Manifold::new(&positions, &indices)
                .map_err(|_| Error::InvalidInput("boolean backend rejected solid"))
        };
        let raw = catch_unwind(AssertUnwindSafe(|| {
            let a = convert(left)?;
            let b = convert(right)?;
            match compute_boolean(
                &a,
                &b,
                match operation {
                    BooleanOperation::Union => OpType::Add,
                    BooleanOperation::Intersection => OpType::Intersect,
                    BooleanOperation::Difference => OpType::Subtract,
                },
            ) {
                Ok(result) => Ok(Some(result)),
                // Pinned 0.2.1 rejects empty output in Hmesh construction.
                Err(message) if message == "empty pos matrix" || message == "empty idx matrix" => {
                    Ok(None)
                }
                Err(_) => Err(Error::Numerical("boolean backend failed")),
            }
        }))
        .map_err(|_| Error::Numerical("boolean backend panicked"))??;
        let count = raw.as_ref().map_or(0, |r| r.hs.len() / 3);
        if count > options.maximum_output_triangles.min(10_000_000)
            || raw.as_ref().is_some_and(|r| r.ps.len() > 5_000_000)
        {
            return Err(Error::ResourceLimit("boolean output elements"));
        }
        let mut sources = Vec::with_capacity(count);
        let mut repair = None;
        let surface = if let Some(raw) = raw {
            if raw.hs.len() % 3 != 0
                || raw
                    .hs
                    .iter()
                    .any(|h| h.tail >= raw.ps.len() || h.tail > u32::MAX as usize)
            {
                return Err(Error::Numerical("boolean output shape"));
            }
            let vertices = raw
                .ps
                .iter()
                .map(|p| origin + Vector3::new(p.x, p.y, p.z) * scale)
                .collect();
            let triangles = raw
                .hs
                .as_chunks::<3>()
                .0
                .iter()
                .map(|h| [h[0].tail as u32, h[1].tail as u32, h[2].tail as u32])
                .collect();
            let mut result = HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles)?)?;
            match validate_solid(
                &result,
                options.tolerance_m,
                options.maximum_validation_work.saturating_sub(work),
            ) {
                Ok(used) => work += used,
                Err(
                    error @ Error::InvalidInput("self-intersecting or touching surface triangles"),
                ) if options.maximum_repair_work > 0 => {
                    let magnitude = result
                        .mesh()
                        .vertices()
                        .iter()
                        .flat_map(|p| p.iter())
                        .fold(0.0_f64, |a, b| a.max(b.abs()));
                    let plane_tolerance = (64.0 * f64::EPSILON * magnitude
                        + 1e-6 * options.tolerance_m)
                        .min(0.01 * options.tolerance_m);
                    let improved = improve_thin_triangles(
                        &result,
                        PlanarRemeshOptions {
                            minimum_altitude_m: options.tolerance_m,
                            minimum_quality: 0.01,
                            plane_tolerance_m: plane_tolerance,
                            maximum_surface_deviation_m: 0.1 * options.tolerance_m,
                            maximum_work: options.maximum_repair_work,
                        },
                    )?;
                    if improved.diagnostics.flips == 0 {
                        return Err(error);
                    }
                    let remaining = options
                        .maximum_repair_work
                        .saturating_sub(improved.diagnostics.work);
                    if remaining == 0 {
                        return Err(Error::ResourceLimit("boolean repair work"));
                    }
                    let used = validate_solid(&improved.surface, options.tolerance_m, remaining)?;
                    work = options
                        .maximum_validation_work
                        .checked_add(used)
                        .ok_or(Error::ResourceLimit("boolean validation work"))?;
                    result = improved.surface;
                    repair = Some(improved.diagnostics);
                }
                Err(error) => return Err(error),
            }
            let indices = [
                SurfaceIndex::new(left.mesh()),
                SurfaceIndex::new(right.mesh()),
            ];
            for face in 0..result.mesh().triangles().len() {
                let points = result
                    .mesh()
                    .triangle_points(face)
                    .expect("validated triangle");
                let center =
                    points[0] + (points[1] - points[0]) / 3.0 + (points[2] - points[0]) / 3.0;
                let normal = (points[1] - points[0])
                    .cross(&(points[2] - points[0]))
                    .normalize();
                let mut source = None;
                for (i, input) in [left, right].into_iter().enumerate() {
                    let closest = indices[i].closest_point(center)?;
                    let [a, b, c] = input
                        .mesh()
                        .triangle_points(closest.face)
                        .expect("source face");
                    let n = (b - a).cross(&(c - a)).normalize();
                    let sign = if i == 1 && matches!(operation, BooleanOperation::Difference) {
                        -1.0
                    } else {
                        1.0
                    };
                    if closest.distance_m <= options.tolerance_m
                        && normal.dot(&n) * sign > 1.0 - 1e-8
                        && points
                            .iter()
                            .all(|p| (p - a).dot(&n).abs() <= options.tolerance_m)
                    {
                        source = Some(SourceFace {
                            operand: if i == 0 {
                                Operand::Left
                            } else {
                                Operand::Right
                            },
                            triangle: closest.face,
                        });
                        break;
                    }
                }
                sources.push(source.ok_or(Error::Numerical(
                    "boolean face has no verified input support",
                ))?);
            }
            Some(result)
        } else {
            None
        };
        Ok(BooleanResult {
            surface,
            sources,
            diagnostics: BooleanDiagnostics {
                backend: "boolmesh-0.2.1-f64",
                input_triangles: counts,
                output_triangles: count,
                input_face_product: pairs,
                validation_work: work,
                repair,
                normalization_scale_m: scale,
            },
        })
    }
}

/// Validate closedness, embeddedness and outward/void shell orientation.
pub fn validate_solid(
    surface: &HalfEdgeMesh,
    tolerance_m: f64,
    maximum_work: usize,
) -> Result<usize> {
    if !surface.is_closed() {
        return Err(Error::InvalidInput("boolean requires a closed solid"));
    }
    let mut work = validate_embedding(surface, tolerance_m, maximum_work)?;
    let components = connected_components(surface);
    let mesh = surface.mesh();
    for (i, faces) in components.iter().enumerate() {
        let first = mesh.triangle_points(faces[0]).unwrap();
        let witness = first[0] + (first[1] - first[0]) / 3.0 + (first[2] - first[0]) / 3.0;
        let volume: f64 = faces
            .iter()
            .map(|&f| {
                let [a, b, c] = mesh.triangle_points(f).unwrap().map(|p| p - first[0]);
                a.dot(&b.cross(&c)) / 6.0
            })
            .sum();
        let mut depth = 0;
        for (j, other) in components.iter().enumerate() {
            if i == j {
                continue;
            }
            work = work
                .checked_add(other.len())
                .ok_or(Error::ResourceLimit("solid shell validation"))?;
            if work > maximum_work {
                return Err(Error::ResourceLimit("solid shell validation"));
            }
            let angle: f64 = other
                .iter()
                .map(|&f| {
                    let [a, b, c] = mesh.triangle_points(f).unwrap().map(|p| p - witness);
                    let (la, lb, lc) = (a.norm(), b.norm(), c.norm());
                    2.0 * a
                        .dot(&b.cross(&c))
                        .atan2(la * lb * lc + a.dot(&b) * lc + b.dot(&c) * la + c.dot(&a) * lb)
                })
                .sum();
            if angle.abs() > 2.0 * std::f64::consts::PI {
                depth += 1;
            }
        }
        if !volume.is_finite()
            || volume.abs() <= tolerance_m.powi(3)
            || (volume > 0.0) != (depth % 2 == 0)
        {
            return Err(Error::InvalidInput(
                "incorrect solid shell orientation or unresolved volume",
            ));
        }
    }
    Ok(work)
}
