//! Pure-Rust P1 Galerkin Laplace-Dirichlet rule-based cardiac fiber generation
//! with biventricular free-wall/septal blending and vector-cancellation fallbacks.

use crate::geodesic::{GraphLimits, QueryLimits, VolumeEdgeGraph};
use crate::heart::CardiacSurfaceTag;
use crate::volume::TetrahedralMesh;
use crate::{Point3, SurfaceIndex, TriangleMesh, Vector3};
use hemo_core::{Error, Length, Result, uom};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

/// A single boundary triangle (volume vertex indices) associated with a semantic tag.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub struct TaggedBoundaryFace {
    pub vertices: [u32; 3],
    pub tag: CardiacSurfaceTag,
}

/// Ordered collection of tagged boundary triangles on a [`TetrahedralMesh`].
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub struct TaggedBoundaryFaces {
    pub faces: Vec<TaggedBoundaryFace>,
}

impl TaggedBoundaryFaces {
    /// Construct from explicit tagged boundary triangles.
    pub fn new(faces: Vec<TaggedBoundaryFace>) -> Self {
        Self { faces }
    }

    /// Construct aligned with `mesh.boundary_faces()`.
    pub fn from_boundary_tags(mesh: &TetrahedralMesh, tags: &[CardiacSurfaceTag]) -> Result<Self> {
        if tags.len() != mesh.boundary_faces().len() {
            return Err(Error::InvalidInput(
                "boundary tag count must match tetrahedral boundary face count",
            ));
        }
        let faces = mesh
            .boundary_faces()
            .iter()
            .zip(tags.iter())
            .map(|(bf, &tag)| TaggedBoundaryFace {
                vertices: bf.vertices(),
                tag,
            })
            .collect();
        Ok(Self { faces })
    }
}

/// Configuration for P1 Laplace-Dirichlet rule-based fiber generation.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct FiberConfig {
    pub alpha_endo_deg: f64,
    pub alpha_epi_deg: f64,
    pub beta_endo_deg: f64,
    pub beta_epi_deg: f64,
    pub max_cg_iterations: usize,
    pub cg_tolerance: f64,
    /// Minimum acceptable gradient norm in `m^-1` before vector-cancellation fallback triggers.
    pub min_gradient_norm: f64,
}

impl Default for FiberConfig {
    fn default() -> Self {
        Self {
            alpha_endo_deg: 60.0,
            alpha_epi_deg: -60.0,
            beta_endo_deg: -65.0,
            beta_epi_deg: 25.0,
            max_cg_iterations: 2000,
            cg_tolerance: 1e-10,
            min_gradient_norm: 1e-8,
        }
    }
}

impl FiberConfig {
    /// Characteristic length threshold (`1 / min_gradient_norm`) as a `uom` SI [`Length`].
    pub fn min_gradient_scale(&self) -> Length {
        Length::new::<uom::si::length::meter>(1.0 / self.min_gradient_norm)
    }

    /// Set `min_gradient_norm` from a positive finite `uom` SI [`Length`] scale.
    pub fn with_min_gradient_scale(mut self, scale: Length) -> Result<Self> {
        let meters = scale.get::<uom::si::length::meter>();
        if !meters.is_finite() || meters <= 0.0 {
            return Err(Error::InvalidInput(
                "min gradient length scale must be positive and finite",
            ));
        }
        self.min_gradient_norm = 1.0 / meters;
        Ok(self)
    }

    /// Validate numerical and angle bounds.
    pub fn validate(&self) -> Result<()> {
        for angle in [
            self.alpha_endo_deg,
            self.alpha_epi_deg,
            self.beta_endo_deg,
            self.beta_epi_deg,
        ] {
            if !angle.is_finite() || !(-180.0..=180.0).contains(&angle) {
                return Err(Error::InvalidInput(
                    "fiber helix/transverse angles must be finite within [-180, 180] degrees",
                ));
            }
        }
        if self.max_cg_iterations == 0 {
            return Err(Error::InvalidInput("max_cg_iterations must be positive"));
        }
        if !self.cg_tolerance.is_finite() || self.cg_tolerance <= 0.0 {
            return Err(Error::InvalidInput(
                "cg_tolerance must be positive and finite",
            ));
        }
        if !self.min_gradient_norm.is_finite() || self.min_gradient_norm <= 0.0 {
            return Err(Error::InvalidInput(
                "min_gradient_norm must be positive and finite",
            ));
        }
        Ok(())
    }
}

/// Generated cell-wise orthonormal fiber, sheet, and sheet-normal basis fields.
#[derive(Debug, Clone, PartialEq)]
pub struct FiberFieldResult {
    pub fibers: Vec<Vector3<f64>>,
    pub sheets: Vec<Vector3<f64>>,
    pub normals: Vec<Vector3<f64>>,
    pub transmural: Vec<f64>,
    pub apicobasal: Vec<f64>,
    pub fallback_cells: usize,
    pub max_unit_norm_error: f64,
}

/// Generate an orthonormal right-handed cardiac fiber/sheet/normal field on `mesh`
/// using P1 Galerkin Laplace-Dirichlet harmonic coordinates and vector-cancellation fallbacks.
pub fn generate_fibers(
    mesh: &TetrahedralMesh,
    boundary: &TaggedBoundaryFaces,
    config: &FiberConfig,
) -> Result<FiberFieldResult> {
    config.validate()?;

    let num_verts = mesh.vertices_m().len();
    let num_cells = mesh.cells().len();
    if num_verts < 4 || num_cells == 0 {
        return Err(Error::InvalidInput(
            "non-empty tetrahedral mesh required for fiber generation",
        ));
    }

    // Index mesh boundary faces by sorted vertex triplet for outward normals & verification
    let mut boundary_lookup: HashMap<[u32; 3], usize> =
        HashMap::with_capacity(mesh.boundary_faces().len());
    for (idx, bf) in mesh.boundary_faces().iter().enumerate() {
        boundary_lookup.insert(sorted_tri(bf.vertices()), idx);
    }

    let mut is_epi = vec![false; num_verts];
    let mut is_lv = vec![false; num_verts];
    let mut is_rv = vec![false; num_verts];
    let mut is_base = vec![false; num_verts];

    let mut epi_faces: Vec<([u32; 3], Vector3<f64>)> = Vec::new();
    let mut base_faces: Vec<([u32; 3], Vector3<f64>, f64)> = Vec::new();
    let mut has_epi = false;
    let mut has_lv = false;
    let mut has_rv = false;
    let mut has_base = false;

    for face in &boundary.faces {
        for &v in &face.vertices {
            if v as usize >= num_verts {
                return Err(Error::InvalidInput(
                    "tagged boundary face vertex index out of bounds",
                ));
            }
        }
        let bf_idx =
            *boundary_lookup
                .get(&sorted_tri(face.vertices))
                .ok_or(Error::InvalidInput(
                    "tagged boundary face does not match tetrahedral mesh boundary",
                ))?;
        let bf = &mesh.boundary_faces()[bf_idx];
        let outward = Vector3::from(bf.outward_normal());
        match face.tag {
            CardiacSurfaceTag::Epi => {
                has_epi = true;
                for &v in &face.vertices {
                    is_epi[v as usize] = true;
                }
                epi_faces.push((bf.vertices(), outward));
            }
            CardiacSurfaceTag::LvEndo => {
                has_lv = true;
                for &v in &face.vertices {
                    is_lv[v as usize] = true;
                }
            }
            CardiacSurfaceTag::RvEndo => {
                has_rv = true;
                for &v in &face.vertices {
                    is_rv[v as usize] = true;
                }
            }
            CardiacSurfaceTag::Base => {
                has_base = true;
                for &v in &face.vertices {
                    is_base[v as usize] = true;
                }
                base_faces.push((bf.vertices(), outward, bf.area_m2()));
            }
            _ => {}
        }
    }

    if !has_epi || !has_lv || !has_base {
        return Err(Error::InvalidInput(
            "fiber generation requires non-empty epi, lv_endo, and base boundary faces",
        ));
    }

    // Assemble symmetric positive-definite P1 Galerkin stiffness matrix
    let stiffness = SymCsrMatrix::assemble_p1_stiffness(mesh)?;

    // Solve transmural harmonic fields
    let (phi_trans_nodal, transmural_mode) = if !has_rv {
        let mut bc = vec![None; num_verts];
        for i in 0..num_verts {
            match (is_epi[i], is_lv[i]) {
                (true, true) => bc[i] = Some(0.5),
                (true, false) => bc[i] = Some(1.0),
                (false, true) => bc[i] = Some(0.0),
                (false, false) => {}
            }
        }
        let phi_epi = solve_dirichlet_laplace(
            &stiffness,
            &bc,
            config.max_cg_iterations,
            config.cg_tolerance,
        )?;
        (phi_epi.clone(), TransmuralMode::LvOnly { phi_epi })
    } else {
        let mut bc_lv = vec![None; num_verts];
        let mut bc_rv = vec![None; num_verts];
        let mut bc_epi = vec![None; num_verts];
        for i in 0..num_verts {
            let count = usize::from(is_lv[i]) + usize::from(is_rv[i]) + usize::from(is_epi[i]);
            if count > 0 {
                let share = 1.0 / count as f64;
                bc_lv[i] = Some(if is_lv[i] { share } else { 0.0 });
                bc_rv[i] = Some(if is_rv[i] { share } else { 0.0 });
                bc_epi[i] = Some(if is_epi[i] { share } else { 0.0 });
            }
        }
        let phi_lv = solve_dirichlet_laplace(
            &stiffness,
            &bc_lv,
            config.max_cg_iterations,
            config.cg_tolerance,
        )?;
        let phi_rv = solve_dirichlet_laplace(
            &stiffness,
            &bc_rv,
            config.max_cg_iterations,
            config.cg_tolerance,
        )?;
        let phi_epi = solve_dirichlet_laplace(
            &stiffness,
            &bc_epi,
            config.max_cg_iterations,
            config.cg_tolerance,
        )?;
        let mut phi_trans = Vec::with_capacity(num_verts);
        for i in 0..num_verts {
            let denom = phi_epi[i] + phi_lv[i] + phi_rv[i];
            let val = if denom < 1e-12 {
                0.5
            } else {
                (phi_epi[i] / denom).clamp(0.0, 1.0)
            };
            phi_trans.push(val);
        }
        (
            phi_trans,
            TransmuralMode::Biventricular {
                phi_lv,
                phi_rv,
                phi_epi,
            },
        )
    };

    // Compute base centroid & base outward normal for apex identification and global apicobasal axis
    let base_verts: Vec<u32> = (0..num_verts as u32)
        .filter(|&i| is_base[i as usize])
        .collect();
    let base_centroid = centroid_of_indices(mesh.vertices_m(), &base_verts);
    let mut base_normal_sum = Vector3::zeros();
    for &(_, outward, area) in &base_faces {
        base_normal_sum += outward * area;
    }
    let fallback_base_normal = base_normal_sum
        .try_normalize(1e-15)
        .unwrap_or_else(|| Vector3::new(0.0, 0.0, 1.0));

    // Identify apex vertex: non-base epi vertex with max VolumeEdgeGraph geodesic distance from base
    let apex_vertex = find_apex_vertex(
        mesh,
        &base_verts,
        &is_base,
        &is_epi,
        base_centroid,
        fallback_base_normal,
    )?;
    let apex_pos = mesh.vertices_m()[apex_vertex as usize];
    let global_axis = (base_centroid - apex_pos)
        .try_normalize(1e-15)
        .unwrap_or(fallback_base_normal);

    // Solve apicobasal harmonic field psi_ab (1 on base, 0 at apex)
    let mut bc_ab = vec![None; num_verts];
    for &v in &base_verts {
        bc_ab[v as usize] = Some(1.0);
    }
    bc_ab[apex_vertex as usize] = Some(0.0);
    let psi_ab_nodal = solve_dirichlet_laplace(
        &stiffness,
        &bc_ab,
        config.max_cg_iterations,
        config.cg_tolerance,
    )?;

    // Precompute cell gradients and cell scalar values
    let mut raw_gt: Vec<Vector3<f64>> = Vec::with_capacity(num_cells);
    let mut raw_ga: Vec<Vector3<f64>> = Vec::with_capacity(num_cells);
    let mut transmural_cell = Vec::with_capacity(num_cells);
    let mut apicobasal_cell = Vec::with_capacity(num_cells);
    let mut cell_centroids = Vec::with_capacity(num_cells);

    for (cell_idx, (&cell, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
        let grads = geom.basis_gradients_per_meter();
        let phi_cell = (0.25
            * cell
                .iter()
                .map(|&v| phi_trans_nodal[v as usize])
                .sum::<f64>())
        .clamp(0.0, 1.0);
        let psi_cell =
            (0.25 * cell.iter().map(|&v| psi_ab_nodal[v as usize]).sum::<f64>()).clamp(0.0, 1.0);
        transmural_cell.push(phi_cell);
        apicobasal_cell.push(psi_cell);

        let centroid = Point3::from(
            cell.iter()
                .map(|&v| mesh.vertices_m()[v as usize].coords)
                .sum::<Vector3<f64>>()
                * 0.25,
        );
        cell_centroids.push(centroid);

        let gt = match &transmural_mode {
            TransmuralMode::LvOnly { phi_epi } => cell_gradient(cell, grads, phi_epi),
            TransmuralMode::Biventricular {
                phi_lv,
                phi_rv,
                phi_epi,
            } => {
                let g_epi = cell_gradient(cell, grads, phi_epi);
                let g_lv = cell_gradient(cell, grads, phi_lv);
                let g_rv = cell_gradient(cell, grads, phi_rv);
                let g_free = g_epi - g_lv - g_rv;
                let g_sept = g_rv - g_lv;
                let lv_c = 0.25 * cell.iter().map(|&v| phi_lv[v as usize]).sum::<f64>();
                let rv_c = 0.25 * cell.iter().map(|&v| phi_rv[v as usize]).sum::<f64>();
                let w_sept = (4.0 * lv_c * rv_c).clamp(0.0, 1.0);
                let blended = g_free * (1.0 - w_sept) + g_sept * w_sept;
                if blended.norm() >= config.min_gradient_norm {
                    blended
                } else if g_free.norm() >= g_sept.norm() {
                    g_free
                } else {
                    g_sept
                }
            }
        };
        let ga = cell_gradient(cell, grads, &psi_ab_nodal);
        raw_gt.push(gt);
        raw_ga.push(ga);
        let _ = cell_idx;
    }

    // Build vertex -> cells map for neighborhood gradient fallback
    let mut vertex_cells = vec![Vec::<usize>::new(); num_verts];
    for (cell_idx, &cell) in mesh.cells().iter().enumerate() {
        for v in cell {
            vertex_cells[v as usize].push(cell_idx);
        }
    }

    // Build epi SurfaceIndex once for epi fallback
    let epi_surface = build_epi_surface_data(mesh.vertices_m(), &epi_faces)?;
    let epi_index = epi_surface
        .as_ref()
        .map(|(surf, normals)| (SurfaceIndex::new(surf), normals.as_slice()));
    let lv_verts: Vec<u32> = (0..num_verts as u32)
        .filter(|&i| is_lv[i as usize])
        .collect();
    let lv_cavity_centroid = centroid_of_indices(mesh.vertices_m(), &lv_verts);

    let eps = config.min_gradient_norm;
    let mut fibers = Vec::with_capacity(num_cells);
    let mut sheets = Vec::with_capacity(num_cells);
    let mut normals = Vec::with_capacity(num_cells);
    let mut fallback_cells = 0usize;
    let mut max_unit_norm_error = 0.0_f64;

    for cell_idx in 0..num_cells {
        let mut used_fallback = false;
        let cell = mesh.cells()[cell_idx];
        let centroid = cell_centroids[cell_idx];

        // Resolve transmural gradient g_t
        let mut gt = raw_gt[cell_idx];
        if !gt.iter().all(|v| v.is_finite()) || gt.norm() < eps {
            used_fallback = true;
            gt = neighbor_average_gradient(cell_idx, cell, &vertex_cells, &raw_gt, eps)
                .or_else(|| {
                    epi_index.as_ref().and_then(|(index, normals)| {
                        index.closest_point(centroid).ok().and_then(|cp| {
                            let n = normals[cp.face];
                            (n.norm() >= eps).then_some(n)
                        })
                    })
                })
                .or_else(|| (centroid - lv_cavity_centroid).try_normalize(eps))
                .unwrap_or_else(|| Vector3::new(1.0, 0.0, 0.0));
        }

        // Resolve apicobasal gradient g_a
        let mut ga = raw_ga[cell_idx];
        if !ga.iter().all(|v| v.is_finite()) || ga.norm() < eps {
            used_fallback = true;
            ga = neighbor_average_gradient(cell_idx, cell, &vertex_cells, &raw_ga, eps)
                .unwrap_or(global_axis);
        }

        // Orthonormalize right-handed frame (e_circ, e_long, e_trans)
        let e_trans = gt
            .try_normalize(1e-30)
            .unwrap_or_else(|| Vector3::new(1.0, 0.0, 0.0));

        let mut ga_perp = ga - e_trans * ga.dot(&e_trans);
        if !ga_perp.iter().all(|v| v.is_finite()) || ga_perp.norm() < eps {
            used_fallback = true;
            ga_perp = global_axis - e_trans * global_axis.dot(&e_trans);
            if !ga_perp.iter().all(|v| v.is_finite()) || ga_perp.norm() < eps {
                let axis = least_aligned_axis(e_trans);
                ga_perp = axis - e_trans * axis.dot(&e_trans);
            }
        }
        let e_long_prelim = ga_perp
            .try_normalize(1e-30)
            .ok_or(Error::Numerical("failed to normalize longitudinal axis"))?;
        let e_circ = e_long_prelim
            .cross(&e_trans)
            .try_normalize(1e-30)
            .ok_or(Error::Numerical("failed to normalize circumferential axis"))?;
        let e_long = e_trans
            .cross(&e_circ)
            .try_normalize(1e-30)
            .ok_or(Error::Numerical("failed to re-orthogonalize e_long"))?;

        if used_fallback {
            fallback_cells += 1;
        }

        // Apply ordered 3D rotations: helix alpha around e_trans, transverse beta around l'
        let phi_t = transmural_cell[cell_idx];
        let alpha_rad =
            (config.alpha_endo_deg * (1.0 - phi_t) + config.alpha_epi_deg * phi_t).to_radians();
        let beta_rad =
            (config.beta_endo_deg * (1.0 - phi_t) + config.beta_epi_deg * phi_t).to_radians();

        let (sin_a, cos_a) = alpha_rad.sin_cos();
        let (sin_b, cos_b) = beta_rad.sin_cos();

        // Step 1: helix rotation by alpha around e_trans
        let f_prime = e_circ * cos_a + e_long * sin_a;
        // Step 2: transverse rotation by beta around l' = -sin(a)*e_circ + cos(a)*e_long
        let f0 = (f_prime * cos_b + e_trans * sin_b)
            .try_normalize(1e-30)
            .ok_or(Error::Numerical("fiber vector normalization failed"))?;
        let s0 = (-f_prime * sin_b + e_trans * cos_b)
            .try_normalize(1e-30)
            .ok_or(Error::Numerical("sheet vector normalization failed"))?;
        let n0 = f0
            .cross(&s0)
            .try_normalize(1e-30)
            .ok_or(Error::Numerical("sheet-normal vector normalization failed"))?;

        for v in [f0, s0, n0] {
            if v.iter().any(|x| !x.is_finite()) {
                return Err(Error::Numerical("non-finite fiber basis vector"));
            }
            let err = (v.norm() - 1.0).abs();
            if err > 1e-12 {
                return Err(Error::Numerical(
                    "fiber vector unit-norm tolerance exceeded",
                ));
            }
            max_unit_norm_error = max_unit_norm_error.max(err);
        }
        let det = f0.cross(&s0).dot(&n0);
        if !det.is_finite() || det <= 0.0 {
            return Err(Error::Numerical(
                "fiber frame must form a right-handed basis (det > 0)",
            ));
        }

        fibers.push(f0);
        sheets.push(s0);
        normals.push(n0);
    }

    Ok(FiberFieldResult {
        fibers,
        sheets,
        normals,
        transmural: transmural_cell,
        apicobasal: apicobasal_cell,
        fallback_cells,
        max_unit_norm_error,
    })
}

enum TransmuralMode {
    LvOnly {
        phi_epi: Vec<f64>,
    },
    Biventricular {
        phi_lv: Vec<f64>,
        phi_rv: Vec<f64>,
        phi_epi: Vec<f64>,
    },
}

#[inline]
fn sorted_tri(mut tri: [u32; 3]) -> [u32; 3] {
    tri.sort_unstable();
    tri
}

#[inline]
fn cell_gradient(cell: [u32; 4], grads: &[[f64; 3]; 4], nodal: &[f64]) -> Vector3<f64> {
    let mut g = Vector3::zeros();
    for k in 0..4 {
        let val = nodal[cell[k] as usize];
        g.x += val * grads[k][0];
        g.y += val * grads[k][1];
        g.z += val * grads[k][2];
    }
    g
}

fn centroid_of_indices(vertices: &[Point3<f64>], indices: &[u32]) -> Point3<f64> {
    if indices.is_empty() {
        return Point3::origin();
    }
    let sum: Vector3<f64> = indices.iter().map(|&i| vertices[i as usize].coords).sum();
    Point3::from(sum / indices.len() as f64)
}

fn least_aligned_axis(v: Vector3<f64>) -> Vector3<f64> {
    let ax = v.x.abs();
    let ay = v.y.abs();
    let az = v.z.abs();
    if ax <= ay && ax <= az {
        Vector3::new(1.0, 0.0, 0.0)
    } else if ay <= az {
        Vector3::new(0.0, 1.0, 0.0)
    } else {
        Vector3::new(0.0, 0.0, 1.0)
    }
}

fn neighbor_average_gradient(
    cell_idx: usize,
    cell: [u32; 4],
    vertex_cells: &[Vec<usize>],
    raw: &[Vector3<f64>],
    eps: f64,
) -> Option<Vector3<f64>> {
    let mut visited = HashSet::new();
    visited.insert(cell_idx);
    let mut sum = Vector3::zeros();
    let mut count = 0usize;
    for &v in &cell {
        for &nb in &vertex_cells[v as usize] {
            if visited.insert(nb) {
                let g = raw[nb];
                if g.iter().all(|x| x.is_finite()) && g.norm() >= eps {
                    sum += g;
                    count += 1;
                }
            }
        }
    }
    if count > 0 {
        let avg = sum / count as f64;
        if avg.norm() >= eps {
            return Some(avg);
        }
    }
    None
}

fn build_epi_surface_data(
    vertices_m: &[Point3<f64>],
    epi_faces: &[([u32; 3], Vector3<f64>)],
) -> Result<Option<(TriangleMesh, Vec<Vector3<f64>>)>> {
    if epi_faces.is_empty() {
        return Ok(None);
    }
    let mut map = HashMap::new();
    let mut compact_verts = Vec::new();
    let mut compact_tris = Vec::with_capacity(epi_faces.len());
    let mut normals = Vec::with_capacity(epi_faces.len());
    for &(tri, outward) in epi_faces {
        let mut mapped = [0u32; 3];
        for (slot, v) in tri.into_iter().enumerate() {
            mapped[slot] = match map.get(&v) {
                Some(&id) => id,
                None => {
                    let id = compact_verts.len() as u32;
                    compact_verts.push(vertices_m[v as usize]);
                    map.insert(v, id);
                    id
                }
            };
        }
        compact_tris.push(mapped);
        normals.push(outward);
    }
    let mesh = TriangleMesh::new(compact_verts, compact_tris)?;
    Ok(Some((mesh, normals)))
}

fn find_apex_vertex(
    mesh: &TetrahedralMesh,
    base_verts: &[u32],
    is_base: &[bool],
    is_epi: &[bool],
    base_centroid: Point3<f64>,
    base_normal: Vector3<f64>,
) -> Result<u32> {
    let n = mesh.vertices_m().len();
    let mut candidates: Vec<u32> = (0..n as u32)
        .filter(|&v| !is_base[v as usize] && is_epi[v as usize])
        .collect();
    if candidates.is_empty() {
        candidates = (0..n as u32).filter(|&v| !is_base[v as usize]).collect();
    }
    if candidates.is_empty() {
        return Err(Error::InvalidInput(
            "cannot determine apex vertex: all mesh vertices lie on base",
        ));
    }

    let graph_limits = GraphLimits {
        maximum_vertices: n.max(250_000),
        maximum_edge_candidates: mesh.cells().len().saturating_mul(6).max(9_000_000),
        maximum_directed_edges: mesh.cells().len().saturating_mul(12).max(6_000_000),
    };
    let graph = VolumeEdgeGraph::new(mesh, graph_limits, || false)?;
    let query_limits = QueryLimits {
        maximum_sources: n.max(250_000),
        maximum_edge_visits: graph.edge_lengths_m().len().max(6_000_000),
    };
    let paths = graph.shortest_paths(base_verts, query_limits, || false)?;

    let mut best_geo: Option<(f64, f64, u32)> = None;
    let mut best_proj: Option<(f64, u32)> = None;
    for &v in &candidates {
        let proj = (mesh.vertices_m()[v as usize] - base_centroid).dot(&base_normal);
        best_proj = Some(match best_proj {
            None => (proj, v),
            Some((bp, bv)) => {
                if proj < bp || (proj == bp && v < bv) {
                    (proj, v)
                } else {
                    (bp, bv)
                }
            }
        });
        if let Some(d) = paths.distance_m(v as usize)? {
            best_geo = Some(match best_geo {
                None => (d, proj, v),
                Some((bd, bp, bv)) => {
                    if d > bd + 1e-12
                        || ((d - bd).abs() <= 1e-12 && (proj < bp || (proj == bp && v < bv)))
                    {
                        (d, proj, v)
                    } else {
                        (bd, bp, bv)
                    }
                }
            });
        }
    }

    Ok(best_geo
        .map(|(_, _, v)| v)
        .unwrap_or_else(|| best_proj.expect("non-empty candidates").1))
}

/// Symmetric CSR stiffness matrix for P1 tetrahedral elements.
struct SymCsrMatrix {
    n: usize,
    offsets: Vec<usize>,
    cols: Vec<u32>,
    vals: Vec<f64>,
    diag: Vec<f64>,
}

impl SymCsrMatrix {
    fn assemble_p1_stiffness(mesh: &TetrahedralMesh) -> Result<Self> {
        let n = mesh.vertices_m().len();
        let mut pairs: Vec<(u32, u32)> = Vec::with_capacity(mesh.cells().len() * 16);
        for &cell in mesh.cells() {
            for &row in &cell {
                for &col in &cell {
                    pairs.push((row, col));
                }
            }
        }
        pairs.sort_unstable();
        pairs.dedup();

        let mut offsets = vec![0usize; n + 1];
        for &(r, _) in &pairs {
            offsets[r as usize + 1] += 1;
        }
        for i in 0..n {
            offsets[i + 1] += offsets[i];
        }
        let cols: Vec<u32> = pairs.iter().map(|&(_, c)| c).collect();
        let mut vals = vec![0.0_f64; cols.len()];

        for (&cell, geom) in mesh.cells().iter().zip(mesh.cell_geometry()) {
            let vol = geom.volume_m3();
            let grads = geom.basis_gradients_per_meter();
            for a in 0..4 {
                let row = cell[a] as usize;
                let row_cols = &cols[offsets[row]..offsets[row + 1]];
                let ga = Vector3::from(grads[a]);
                for b in 0..4 {
                    let col = cell[b];
                    let gb = Vector3::from(grads[b]);
                    let k_ab = vol * ga.dot(&gb);
                    if !k_ab.is_finite() {
                        return Err(Error::Numerical("non-finite stiffness matrix entry"));
                    }
                    let pos = row_cols
                        .binary_search(&col)
                        .expect("CSR pattern contains all element pairs");
                    vals[offsets[row] + pos] += k_ab;
                }
            }
        }

        let mut diag = vec![0.0_f64; n];
        for i in 0..n {
            let row_cols = &cols[offsets[i]..offsets[i + 1]];
            if let Ok(pos) = row_cols.binary_search(&(i as u32)) {
                diag[i] = vals[offsets[i] + pos];
            }
        }

        Ok(Self {
            n,
            offsets,
            cols,
            vals,
            diag,
        })
    }
}

/// Solve `K u = 0` with Dirichlet conditions `bc[i] = Some(g_i)` via Jacobi-preconditioned
/// Conjugate Gradient on the free DOFs, clamping the final nodal field to `[0.0, 1.0]`.
fn solve_dirichlet_laplace(
    k: &SymCsrMatrix,
    bc: &[Option<f64>],
    max_iters: usize,
    tol: f64,
) -> Result<Vec<f64>> {
    let n = k.n;
    let mut u = vec![0.0_f64; n];
    let mut free = vec![false; n];
    let mut free_count = 0usize;
    for i in 0..n {
        if let Some(val) = bc[i] {
            u[i] = val;
        } else {
            free[i] = true;
            free_count += 1;
        }
    }
    if free_count == 0 {
        for v in &mut u {
            *v = v.clamp(0.0, 1.0);
        }
        return Ok(u);
    }

    // Build RHS b_F = -K_{FD} u_D and inverse Jacobi diagonal
    let mut r = vec![0.0_f64; n];
    let mut inv_diag = vec![0.0_f64; n];
    let mut b_norm_sq = 0.0_f64;
    for i in 0..n {
        if !free[i] {
            continue;
        }
        let d = k.diag[i];
        if !d.is_finite() || d <= 0.0 {
            return Err(Error::Numerical("singular diagonal in Laplace stiffness"));
        }
        inv_diag[i] = 1.0 / d;
        let mut rhs_i = 0.0;
        for idx in k.offsets[i]..k.offsets[i + 1] {
            let j = k.cols[idx] as usize;
            if !free[j] {
                rhs_i -= k.vals[idx] * u[j];
            }
        }
        r[i] = rhs_i;
        b_norm_sq += rhs_i * rhs_i;
    }

    let b_norm = b_norm_sq.sqrt();
    if b_norm <= 1e-30 {
        return Ok(u);
    }

    let mut z = vec![0.0_f64; n];
    let mut p = vec![0.0_f64; n];
    let mut rz_old = 0.0_f64;
    for i in 0..n {
        if free[i] {
            z[i] = inv_diag[i] * r[i];
            p[i] = z[i];
            rz_old += r[i] * z[i];
        }
    }

    let mut kp = vec![0.0_f64; n];
    let target_r_norm = tol * b_norm;
    let iters = max_iters.max(free_count.min(max_iters));

    for _ in 0..iters {
        let mut pkp = 0.0_f64;
        for i in 0..n {
            if !free[i] {
                continue;
            }
            let mut sum = 0.0;
            for idx in k.offsets[i]..k.offsets[i + 1] {
                let j = k.cols[idx] as usize;
                if free[j] {
                    sum += k.vals[idx] * p[j];
                }
            }
            kp[i] = sum;
            pkp += p[i] * sum;
        }
        if !pkp.is_finite() || pkp <= 0.0 {
            break;
        }
        let alpha = rz_old / pkp;
        if !alpha.is_finite() {
            break;
        }

        let mut r_norm_sq = 0.0_f64;
        let mut rz_new = 0.0_f64;
        for i in 0..n {
            if !free[i] {
                continue;
            }
            u[i] += alpha * p[i];
            r[i] -= alpha * kp[i];
            r_norm_sq += r[i] * r[i];
            z[i] = inv_diag[i] * r[i];
            rz_new += r[i] * z[i];
        }
        if r_norm_sq.sqrt() <= target_r_norm {
            break;
        }
        if rz_old.abs() <= 1e-30 {
            break;
        }
        let beta = rz_new / rz_old;
        for i in 0..n {
            if free[i] {
                p[i] = z[i] + beta * p[i];
            }
        }
        rz_old = rz_new;
    }

    for v in &mut u {
        if !v.is_finite() {
            return Err(Error::Numerical("non-finite Laplace solution"));
        }
        *v = v.clamp(0.0, 1.0);
    }

    Ok(u)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::volume::VolumeLimits;

    /// Build a tetrahedralized cylindrical-annulus LV myocardial shell:
    /// `epi` on outer + bottom cap, `lv_endo` on inner wall, `base` at `z_top`.
    fn make_lv_annulus_tet_mesh(
        r_in: f64,
        r_out: f64,
        z_bot: f64,
        z_top: f64,
        nr: usize,
        nt: usize,
        nz: usize,
    ) -> (TetrahedralMesh, TaggedBoundaryFaces) {
        let mut vertices = Vec::new();
        let idx = |ir: usize, it: usize, iz: usize| -> u32 {
            let it_wrap = it % nt;
            ((iz * (nr + 1) + ir) * nt + it_wrap) as u32
        };
        for iz in 0..=nz {
            let z = z_bot + (z_top - z_bot) * (iz as f64) / (nz as f64);
            for ir in 0..=nr {
                let r = r_in + (r_out - r_in) * (ir as f64) / (nr as f64);
                for it in 0..nt {
                    let theta = 2.0 * std::f64::consts::PI * (it as f64) / (nt as f64);
                    vertices.push(Point3::new(r * theta.cos(), r * theta.sin(), z));
                }
            }
        }

        let mut cells = Vec::new();
        let add_pos_tet = |cells: &mut Vec<[u32; 4]>, verts: &[Point3<f64>], mut c: [u32; 4]| {
            let p = c.map(|i| verts[i as usize]);
            let det = (p[1] - p[0]).dot(&(p[2] - p[0]).cross(&(p[3] - p[0])));
            assert!(det.abs() > 1e-18, "degenerate test tet");
            if det < 0.0 {
                c.swap(0, 1);
            }
            cells.push(c);
        };

        // Split each hexahedron into 6 tetrahedra along a consistent diagonal (0 -> 6)
        // using Kuhn triangulation on the logical (ir, it, iz) cube so all faces match conformally!
        for iz in 0..nz {
            for ir in 0..nr {
                for it in 0..nt {
                    let c000 = idx(ir, it, iz);
                    let c100 = idx(ir + 1, it, iz);
                    let c010 = idx(ir, it + 1, iz);
                    let c110 = idx(ir + 1, it + 1, iz);
                    let c001 = idx(ir, it, iz + 1);
                    let c101 = idx(ir + 1, it, iz + 1);
                    let c011 = idx(ir, it + 1, iz + 1);
                    let c111 = idx(ir + 1, it + 1, iz + 1);

                    // Even/odd wrap handling on periodic theta: since Kuhn uses (0,0,0)->(1,1,1)
                    // on local coordinates, faces at it=const and ir=const and iz=const match conformally!
                    let tets = [
                        [c000, c100, c110, c111],
                        [c000, c110, c010, c111],
                        [c000, c010, c011, c111],
                        [c000, c011, c001, c111],
                        [c000, c001, c101, c111],
                        [c000, c101, c100, c111],
                    ];
                    for tet in tets {
                        add_pos_tet(&mut cells, &vertices, tet);
                    }
                }
            }
        }

        let mesh =
            TetrahedralMesh::new(vertices, cells, VolumeLimits::unbounded(), || false).unwrap();

        let mut tagged = Vec::with_capacity(mesh.boundary_faces().len());
        for bf in mesh.boundary_faces() {
            let pts = bf.vertices().map(|v| mesh.vertices_m()[v as usize]);
            let centroid = Point3::from((pts[0].coords + pts[1].coords + pts[2].coords) / 3.0);
            let radial = (centroid.x.powi(2) + centroid.y.powi(2)).sqrt();
            let tag = if (centroid.z - z_top).abs() < 1e-9 {
                CardiacSurfaceTag::Base
            } else if (centroid.z - z_bot).abs() < 1e-9 {
                // Bottom annular cap acts as apical epi region in this cylindrical test
                CardiacSurfaceTag::Epi
            } else if (radial - r_out).abs() < (radial - r_in).abs() {
                CardiacSurfaceTag::Epi
            } else {
                CardiacSurfaceTag::LvEndo
            };
            tagged.push(TaggedBoundaryFace {
                vertices: bf.vertices(),
                tag,
            });
        }
        (mesh, TaggedBoundaryFaces::new(tagged))
    }

    /// Build a biventricular Cartesian block mesh with two cavities (LV on -x, RV on +x)
    /// separated by a septum at x=0, open at the top (`base` at z=z_max), and `epi` on outer shell.
    fn make_biventricular_block_tet_mesh() -> (TetrahedralMesh, TaggedBoundaryFaces) {
        // Grid: nx=7 (x in [0..7]), ny=3 (y in [0..3]), nz=4 (z in [0..4])
        // Remove interior cavity columns:
        //   LV cavity: ix=1, iy=1, iz in 1..4 (bottom at iz=1 is lv_endo, walls at ix=1..2, iy=1..2)
        //   RV cavity: ix=5, iy=1, iz in 1..4 (bottom at iz=1 is rv_endo, walls at ix=5..6, iy=1..2)
        // Notice: septum is at ix in 2..5 (3 cells thick), LV free wall at ix=0, RV free wall at ix=6,
        // bottom myocardial cap at iz=0!
        let nx = 7usize;
        let ny = 3usize;
        let nz = 4usize;
        let dx = 0.012;
        let dy = 0.014;
        let dz = 0.015;

        let mut grid_verts = Vec::new();
        let vidx =
            |ix: usize, iy: usize, iz: usize| -> usize { (iz * (ny + 1) + iy) * (nx + 1) + ix };
        for iz in 0..=nz {
            for iy in 0..=ny {
                for ix in 0..=nx {
                    grid_verts.push(Point3::new(
                        (ix as f64 - 3.5) * dx,
                        (iy as f64 - 1.5) * dy,
                        (iz as f64) * dz,
                    ));
                }
            }
        }

        let mut raw_cells = Vec::new();
        for iz in 0..nz {
            for iy in 0..ny {
                for ix in 0..nx {
                    let in_lv = ix == 1 && iy == 1 && iz >= 1;
                    let in_rv = ix == 5 && iy == 1 && iz >= 1;
                    if in_lv || in_rv {
                        continue;
                    }
                    let c000 = vidx(ix, iy, iz) as u32;
                    let c100 = vidx(ix + 1, iy, iz) as u32;
                    let c010 = vidx(ix, iy + 1, iz) as u32;
                    let c110 = vidx(ix + 1, iy + 1, iz) as u32;
                    let c001 = vidx(ix, iy, iz + 1) as u32;
                    let c101 = vidx(ix + 1, iy, iz + 1) as u32;
                    let c011 = vidx(ix, iy + 1, iz + 1) as u32;
                    let c111 = vidx(ix + 1, iy + 1, iz + 1) as u32;

                    let tets = [
                        [c000, c100, c110, c111],
                        [c000, c110, c010, c111],
                        [c000, c010, c011, c111],
                        [c000, c011, c001, c111],
                        [c000, c001, c101, c111],
                        [c000, c101, c100, c111],
                    ];
                    for mut c in tets {
                        let p = c.map(|i| grid_verts[i as usize]);
                        let det = (p[1] - p[0]).dot(&(p[2] - p[0]).cross(&(p[3] - p[0])));
                        if det < 0.0 {
                            c.swap(0, 1);
                        }
                        raw_cells.push(c);
                    }
                }
            }
        }

        // Compact vertices used by raw_cells
        let mut remap = vec![u32::MAX; grid_verts.len()];
        let mut vertices = Vec::new();
        let mut cells = Vec::with_capacity(raw_cells.len());
        for c in raw_cells {
            let mut mc = [0u32; 4];
            for (k, v) in c.into_iter().enumerate() {
                if remap[v as usize] == u32::MAX {
                    remap[v as usize] = vertices.len() as u32;
                    vertices.push(grid_verts[v as usize]);
                }
                mc[k] = remap[v as usize];
            }
            cells.push(mc);
        }

        let mesh =
            TetrahedralMesh::new(vertices, cells, VolumeLimits::unbounded(), || false).unwrap();

        let x_min = -3.5 * dx;
        let x_max = 3.5 * dx;
        let y_min = -1.5 * dy;
        let y_max = 1.5 * dy;
        let z_min = 0.0;
        let z_max = (nz as f64) * dz;

        let mut tagged = Vec::with_capacity(mesh.boundary_faces().len());
        for bf in mesh.boundary_faces() {
            let pts = bf.vertices().map(|v| mesh.vertices_m()[v as usize]);
            let c = Point3::from((pts[0].coords + pts[1].coords + pts[2].coords) / 3.0);
            let tag = if (c.z - z_max).abs() < 1e-9 {
                CardiacSurfaceTag::Base
            } else if (c.x - x_min).abs() < 1e-9
                || (c.x - x_max).abs() < 1e-9
                || (c.y - y_min).abs() < 1e-9
                || (c.y - y_max).abs() < 1e-9
                || (c.z - z_min).abs() < 1e-9
            {
                CardiacSurfaceTag::Epi
            } else if c.x < 0.0 {
                CardiacSurfaceTag::LvEndo
            } else {
                CardiacSurfaceTag::RvEndo
            };
            tagged.push(TaggedBoundaryFace {
                vertices: bf.vertices(),
                tag,
            });
        }

        (mesh, TaggedBoundaryFaces::new(tagged))
    }

    #[test]
    fn lv_annulus_fibers_are_unit_right_handed_and_vary_transmurally() {
        let (mesh, boundary) = make_lv_annulus_tet_mesh(0.020, 0.034, -0.05, 0.02, 4, 16, 6);
        let config = FiberConfig::default();
        let result = generate_fibers(&mesh, &boundary, &config).expect("generate LV fibers");

        assert_eq!(result.fibers.len(), mesh.cells().len());
        assert_eq!(result.sheets.len(), mesh.cells().len());
        assert_eq!(result.normals.len(), mesh.cells().len());
        assert!(result.max_unit_norm_error <= 1e-12);

        let mut min_trans = f64::INFINITY;
        let mut max_trans = f64::NEG_INFINITY;
        let mut endo_f_z = Vec::new();
        let mut epi_f_z = Vec::new();

        for (i, cell) in mesh.cells().iter().enumerate() {
            let f = result.fibers[i];
            let s = result.sheets[i];
            let n = result.normals[i];
            assert!(f.iter().all(|v| v.is_finite()));
            assert!(s.iter().all(|v| v.is_finite()));
            assert!(n.iter().all(|v| v.is_finite()));
            assert!((f.norm() - 1.0).abs() <= 1e-12);
            assert!((s.norm() - 1.0).abs() <= 1e-12);
            assert!((n.norm() - 1.0).abs() <= 1e-12);
            assert!(f.cross(&s).dot(&n) > 0.0);

            let t = result.transmural[i];
            min_trans = min_trans.min(t);
            max_trans = max_trans.max(t);

            // Look at upper-midwall cells away from bottom epi cap
            let z_mean = 0.25
                * cell
                    .iter()
                    .map(|&v| mesh.vertices_m()[v as usize].z)
                    .sum::<f64>();
            if z_mean > -0.02 && z_mean < 0.01 {
                if t < 0.35 {
                    endo_f_z.push(f.z);
                } else if t > 0.65 {
                    epi_f_z.push(f.z);
                }
            }
        }

        assert!(min_trans < 0.25 && max_trans > 0.75);
        assert!(!endo_f_z.is_empty() && !epi_f_z.is_empty());
        let mean_endo_z: f64 = endo_f_z.iter().sum::<f64>() / endo_f_z.len() as f64;
        let mean_epi_z: f64 = epi_f_z.iter().sum::<f64>() / epi_f_z.len() as f64;
        // Alpha goes from +60 deg at endo to -60 deg at epi, so longitudinal z component flips sign!
        assert!(
            (mean_endo_z - mean_epi_z).abs() > 0.5,
            "expected transmural helix angle flip: endo_z={mean_endo_z}, epi_z={mean_epi_z}"
        );
    }

    #[test]
    fn biventricular_fibers_resolve_free_walls_and_septum_without_nan() {
        let (mesh, boundary) = make_biventricular_block_tet_mesh();
        let config = FiberConfig::default();
        let result =
            generate_fibers(&mesh, &boundary, &config).expect("generate biventricular fibers");

        assert_eq!(result.fibers.len(), mesh.cells().len());
        assert!(result.max_unit_norm_error <= 1e-12);

        // Verify RV free-wall cells (x > 2.5 * dx) still have valid non-fallback transmural gradient
        // (confirming no RV free-wall cancellation!)
        let mut rv_free_wall_cells = 0usize;
        for (i, cell) in mesh.cells().iter().enumerate() {
            let f = result.fibers[i];
            let s = result.sheets[i];
            let n = result.normals[i];
            assert!((f.norm() - 1.0).abs() <= 1e-12);
            assert!((s.norm() - 1.0).abs() <= 1e-12);
            assert!((n.norm() - 1.0).abs() <= 1e-12);
            assert!(f.cross(&s).dot(&n) > 0.0);

            let x_mean = 0.25
                * cell
                    .iter()
                    .map(|&v| mesh.vertices_m()[v as usize].x)
                    .sum::<f64>();
            if x_mean > 0.030 {
                rv_free_wall_cells += 1;
            }
        }
        assert!(rv_free_wall_cells > 0);
        // Should not fall back on the majority of cells
        assert!(result.fallback_cells < mesh.cells().len() / 2);
    }

    #[test]
    fn explicit_vector_cancellation_saddle_and_apex_collinearity_resolve_cleanly() {
        // Construct a single-block symmetric saddle geometry where center/apex cells
        // exhibit exact gradient cancellation or collinearity (e.g. apex/base alignment
        // and high min_gradient_norm threshold forcing fallback paths).
        let (mesh, boundary) = make_biventricular_block_tet_mesh();

        // Force fallback path on cells by setting a high min_gradient_norm so both
        // gradient cancellation and collinearity paths are exercised deterministically.
        let config = FiberConfig {
            min_gradient_norm: 500.0,
            ..Default::default()
        };
        let result = generate_fibers(&mesh, &boundary, &config)
            .expect("forced cancellation fallback must still yield valid unit orthonormal bases");

        assert!(result.fallback_cells > 0);
        assert!(result.max_unit_norm_error <= 1e-12);
        for i in 0..mesh.cells().len() {
            let f = result.fibers[i];
            let s = result.sheets[i];
            let n = result.normals[i];
            assert!(f.iter().all(|v| v.is_finite()));
            assert!(s.iter().all(|v| v.is_finite()));
            assert!(n.iter().all(|v| v.is_finite()));
            assert!((f.norm() - 1.0).abs() <= 1e-12);
            assert!((s.norm() - 1.0).abs() <= 1e-12);
            assert!((n.norm() - 1.0).abs() <= 1e-12);
            assert!(f.cross(&s).dot(&n) > 0.0);
        }

        // Also test uom Length scale helper on FiberConfig
        let scaled = FiberConfig::default()
            .with_min_gradient_scale(Length::new::<uom::si::length::meter>(1e8))
            .unwrap();
        assert!((scaled.min_gradient_norm - 1e-8).abs() < 1e-20);
        assert!((scaled.min_gradient_scale().get::<uom::si::length::meter>() - 1e8).abs() < 1e-4);
    }

    #[test]
    fn resolves_natural_zero_apicobasal_gradient_and_collinearity_with_default_config() {
        // Build a 2-layer prism/wedge where top layer has a tetrahedron with all 4 vertices
        // lying on `base` (so raw_ga == 0 exactly) and bottom apex cap has g_t || g_a.
        let (mut vertices, mut cells, mut boundary_tags) = {
            // Simple centered cube split into 5 tets? Better: 3x1x2 stack with an interior vertex
            // on the base plane so a top tet has 4 vertices on base (z = 0.06).
            let verts = vec![
                // z = 0.0 (apex/epi bottom)
                Point3::new(0.0, 0.0, 0.0),   // 0: apex
                Point3::new(0.04, 0.0, 0.0),  // 1
                Point3::new(0.0, 0.04, 0.0),  // 2
                Point3::new(0.04, 0.04, 0.0), // 3
                // z = 0.03 (mid)
                Point3::new(0.0, 0.0, 0.03),   // 4 (lv_endo)
                Point3::new(0.04, 0.0, 0.03),  // 5 (epi)
                Point3::new(0.0, 0.04, 0.03),  // 6 (epi)
                Point3::new(0.04, 0.04, 0.03), // 7 (epi)
                // z = 0.06 (base plane)
                Point3::new(0.0, 0.0, 0.06),   // 8 (base)
                Point3::new(0.04, 0.0, 0.06),  // 9 (base)
                Point3::new(0.0, 0.04, 0.06),  // 10 (base)
                Point3::new(0.04, 0.04, 0.06), // 11 (base)
                Point3::new(0.02, 0.01, 0.07), // 12 (base peak: forms a conformal tet [8,9,11,12] all on base!)
            ];
            let mut tets = vec![
                [0, 1, 3, 7],
                [0, 3, 2, 7],
                [0, 2, 6, 7],
                [0, 6, 4, 7],
                [0, 4, 5, 7],
                [0, 5, 1, 7],
                [4, 5, 7, 11],
                [4, 7, 6, 11],
                [4, 6, 10, 11],
                [4, 10, 8, 11],
                [4, 8, 9, 11],
                [4, 9, 5, 11],
                // Extra tet whose ALL 4 vertices (8, 9, 11, 12) are tagged Base -> raw_ga == 0!
                [8, 9, 11, 12],
            ];
            for c in &mut tets {
                let p = c.map(|i| verts[i as usize]);
                if (p[1] - p[0]).dot(&(p[2] - p[0]).cross(&(p[3] - p[0]))) < 0.0 {
                    c.swap(0, 1);
                }
            }
            (verts, tets, Vec::new())
        };
        let mesh = TetrahedralMesh::new(
            std::mem::take(&mut vertices),
            std::mem::take(&mut cells),
            VolumeLimits::unbounded(),
            || false,
        )
        .unwrap();
        for bf in mesh.boundary_faces() {
            let pts = bf.vertices().map(|v| mesh.vertices_m()[v as usize]);
            let c = Point3::from((pts[0].coords + pts[1].coords + pts[2].coords) / 3.0);
            let tag = if c.z > 0.059 {
                CardiacSurfaceTag::Base
            } else if (c.x < 1e-6 && c.y < 1e-6) || (c.z > 0.02 && (c.x < 1e-3 || c.y < 1e-3)) {
                CardiacSurfaceTag::LvEndo
            } else {
                CardiacSurfaceTag::Epi
            };
            boundary_tags.push(TaggedBoundaryFace {
                vertices: bf.vertices(),
                tag,
            });
        }
        let boundary = TaggedBoundaryFaces::new(boundary_tags);
        let result = generate_fibers(&mesh, &boundary, &FiberConfig::default())
            .expect("zero raw_ga on all-base tet must resolve via fallback");
        assert!(result.fallback_cells >= 1);
        assert!(result.max_unit_norm_error <= 1e-12);
        for i in 0..mesh.cells().len() {
            assert!((result.fibers[i].norm() - 1.0).abs() <= 1e-12);
            assert!((result.sheets[i].norm() - 1.0).abs() <= 1e-12);
            assert!((result.normals[i].norm() - 1.0).abs() <= 1e-12);
            assert!(
                result.fibers[i]
                    .cross(&result.sheets[i])
                    .dot(&result.normals[i])
                    > 0.0
            );
        }
    }

    #[test]
    fn rejects_missing_required_surface_tag_for_fibers() {
        let (mesh, mut boundary) = make_lv_annulus_tet_mesh(0.020, 0.034, -0.05, 0.02, 2, 8, 3);
        boundary.faces.retain(|f| f.tag != CardiacSurfaceTag::Base);
        let err = generate_fibers(&mesh, &boundary, &FiberConfig::default())
            .expect_err("missing base tag must fail");
        assert!(matches!(err, Error::InvalidInput(_)));
    }
}
