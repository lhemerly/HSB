//! Blender-compatible heart geometry contract v1: semantic cardiac surface tags,
//! coordinate-welded tagged triangle meshes, and multi-diagnostic validation.

use crate::{HalfEdgeMesh, Point3, SurfaceIndex, TriangleMesh, Vector3};
use hemo_core::{Area, Error, Length, Result, Volume, uom};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::collections::{HashMap, HashSet, VecDeque};
use std::fmt;

/// Minimum expected cardiac bounding-box maximum dimension in metres (4 cm).
pub const MIN_CARDIAC_EXTENT_M: f64 = 0.04;
/// Maximum expected cardiac bounding-box maximum dimension in metres (25 cm).
pub const MAX_CARDIAC_EXTENT_M: f64 = 0.25;

/// Semantic cardiac surface regions mapped from Blender Material Slots or Object/Node Names.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize, JsonSchema,
)]
#[serde(rename_all = "snake_case")]
pub enum CardiacSurfaceTag {
    Epi,
    LvEndo,
    Base,
    RvEndo,
    Scar,
    Aorta,
    La,
    Ra,
    MitralRing,
    AorticRing,
}

impl CardiacSurfaceTag {
    /// Required surface tags for a valid v1 myocardial shell.
    pub const REQUIRED_TAGS: [Self; 3] = [Self::Epi, Self::LvEndo, Self::Base];

    /// All supported surface tags in canonical reporting order.
    pub const ALL_TAGS: [Self; 10] = [
        Self::Epi,
        Self::LvEndo,
        Self::Base,
        Self::RvEndo,
        Self::Scar,
        Self::Aorta,
        Self::La,
        Self::Ra,
        Self::MitralRing,
        Self::AorticRing,
    ];

    /// Canonical snake_case tag identifier.
    pub const fn as_str(self) -> &'static str {
        match self {
            Self::Epi => "epi",
            Self::LvEndo => "lv_endo",
            Self::Base => "base",
            Self::RvEndo => "rv_endo",
            Self::Scar => "scar",
            Self::Aorta => "aorta",
            Self::La => "la",
            Self::Ra => "ra",
            Self::MitralRing => "mitral_ring",
            Self::AorticRing => "aortic_ring",
        }
    }

    /// Whether this tag is mandatory in v1 heart models.
    pub const fn is_required(self) -> bool {
        matches!(self, Self::Epi | Self::LvEndo | Self::Base)
    }

    /// Deterministic non-zero discriminant for canonical hashing.
    const fn discriminant(self) -> u8 {
        match self {
            Self::Epi => 1,
            Self::LvEndo => 2,
            Self::Base => 3,
            Self::RvEndo => 4,
            Self::Scar => 5,
            Self::Aorta => 6,
            Self::La => 7,
            Self::Ra => 8,
            Self::MitralRing => 9,
            Self::AorticRing => 10,
        }
    }

    /// Map a Blender material slot, object, node, mesh, or group name to a canonical tag.
    ///
    /// Normalization:
    /// 1. Trim surrounding whitespace.
    /// 2. Strip a trailing Blender duplicate suffix `.NNN` (`.` followed by ASCII digits).
    /// 3. Lowercase and replace `-` and ASCII spaces with `_`.
    pub fn from_blender_name(name: &str) -> Option<Self> {
        let trimmed = name.trim();
        if trimmed.is_empty() {
            return None;
        }
        let stem = match trimmed.rsplit_once('.') {
            Some((prefix, suffix))
                if !suffix.is_empty() && suffix.bytes().all(|b| b.is_ascii_digit()) =>
            {
                prefix
            }
            _ => trimmed,
        };
        let normalized: String = stem
            .chars()
            .map(|c| match c {
                '-' | ' ' => '_',
                other => other.to_ascii_lowercase(),
            })
            .collect();
        match normalized.as_str() {
            "epi" => Some(Self::Epi),
            "lv_endo" => Some(Self::LvEndo),
            "base" => Some(Self::Base),
            "rv_endo" => Some(Self::RvEndo),
            "scar" => Some(Self::Scar),
            "aorta" => Some(Self::Aorta),
            "la" => Some(Self::La),
            "ra" => Some(Self::Ra),
            "mitral_ring" => Some(Self::MitralRing),
            "aortic_ring" => Some(Self::AorticRing),
            _ => None,
        }
    }
}

impl fmt::Display for CardiacSurfaceTag {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.as_str())
    }
}

/// Welded triangle surface mesh in canonical Z-up metres carrying per-face semantic tags.
///
/// Unlike [`TriangleMesh`], this type intentionally permits degenerate triangles,
/// open boundaries, non-manifold edges, and inverted normals so [`validate_heart_model`]
/// can emit structured multi-diagnostic repair reports instead of failing on the first defect.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "TaggedTriangleMeshWire")]
pub struct TaggedTriangleMesh {
    vertices: Vec<Point3<f64>>,
    triangles: Vec<[u32; 3]>,
    face_tags: Vec<Option<CardiacSurfaceTag>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct TaggedTriangleMeshWire {
    vertices: Vec<Point3<f64>>,
    triangles: Vec<[u32; 3]>,
    face_tags: Vec<Option<CardiacSurfaceTag>>,
}

impl TryFrom<TaggedTriangleMeshWire> for TaggedTriangleMesh {
    type Error = Error;

    fn try_from(value: TaggedTriangleMeshWire) -> Result<Self> {
        Self::from_raw_parts(value.vertices, value.triangles, value.face_tags)
    }
}

impl TaggedTriangleMesh {
    /// Construct a `TaggedTriangleMesh` from raw vertices, triangle indices, and per-face tags.
    ///
    /// Performs bit-exact coordinate welding (normalizing `-0.0` to `+0.0`) across primitives
    /// and material boundaries while dropping unreferenced vertices and preserving `face_tags`.
    pub fn from_raw_parts(
        raw_vertices: Vec<Point3<f64>>,
        raw_triangles: Vec<[u32; 3]>,
        raw_face_tags: Vec<Option<CardiacSurfaceTag>>,
    ) -> Result<Self> {
        if raw_face_tags.len() != raw_triangles.len() {
            return Err(Error::InvalidInput(
                "face_tags length must match triangles length",
            ));
        }
        if raw_vertices
            .iter()
            .any(|p| p.coords.iter().any(|v| !v.is_finite()))
        {
            return Err(Error::InvalidInput("mesh coordinates must be finite"));
        }

        let mut lookup: HashMap<[u64; 3], u32> = HashMap::new();
        let mut vertices = Vec::new();
        let mut triangles = Vec::with_capacity(raw_triangles.len());

        for face in raw_triangles {
            let mut mapped = [0u32; 3];
            for (slot, old_idx) in face.into_iter().enumerate() {
                let p = raw_vertices
                    .get(old_idx as usize)
                    .copied()
                    .ok_or(Error::InvalidInput("triangle vertex index out of bounds"))?;
                let normalized = normalize_point(p);
                let key = [
                    normalized.x.to_bits(),
                    normalized.y.to_bits(),
                    normalized.z.to_bits(),
                ];
                mapped[slot] = match lookup.get(&key) {
                    Some(&id) => id,
                    None => {
                        let id = u32::try_from(vertices.len())
                            .map_err(|_| Error::ResourceLimit("vertex index exceeds u32"))?;
                        vertices.push(normalized);
                        lookup.insert(key, id);
                        id
                    }
                };
            }
            triangles.push(mapped);
        }

        Ok(Self {
            vertices,
            triangles,
            face_tags: raw_face_tags,
        })
    }

    pub fn vertices(&self) -> &[Point3<f64>] {
        &self.vertices
    }

    pub fn triangles(&self) -> &[[u32; 3]] {
        &self.triangles
    }

    pub fn face_tags(&self) -> &[Option<CardiacSurfaceTag>] {
        &self.face_tags
    }

    /// Convert into a validated [`TriangleMesh`] (rejecting degenerate triangles or empty meshes).
    pub fn to_triangle_mesh(&self) -> Result<TriangleMesh> {
        TriangleMesh::new(self.vertices.clone(), self.triangles.clone())
    }

    /// Axis-aligned bounding box in canonical metres.
    pub fn bounding_box_m(&self) -> BoundingBoxMeters {
        compute_bounding_box(&self.vertices)
    }

    /// Deterministic `"sha256:<64-hex>"` content hash over normalized vertex coordinates,
    /// triangle vertex indices, and face tag discriminants.
    pub fn canonical_model_hash(&self) -> String {
        let mut hasher = Sha256::new();
        hasher.update(b"hemo-heart-model-v1\0");
        hasher.update((self.vertices.len() as u64).to_le_bytes());
        for p in &self.vertices {
            let n = normalize_point(*p);
            hasher.update(n.x.to_le_bytes());
            hasher.update(n.y.to_le_bytes());
            hasher.update(n.z.to_le_bytes());
        }
        hasher.update((self.triangles.len() as u64).to_le_bytes());
        for &[a, b, c] in &self.triangles {
            hasher.update(a.to_le_bytes());
            hasher.update(b.to_le_bytes());
            hasher.update(c.to_le_bytes());
        }
        hasher.update((self.face_tags.len() as u64).to_le_bytes());
        for &tag in &self.face_tags {
            let disc = tag.map_or(0u8, CardiacSurfaceTag::discriminant);
            hasher.update([disc]);
        }
        let digest = hasher.finalize();
        let mut hex = String::with_capacity(7 + 64);
        hex.push_str("sha256:");
        for byte in digest {
            use std::fmt::Write as _;
            let _ = write!(&mut hex, "{byte:02x}");
        }
        hex
    }
}

#[inline]
fn normalize_point(p: Point3<f64>) -> Point3<f64> {
    Point3::new(
        if p.x == 0.0 { 0.0 } else { p.x },
        if p.y == 0.0 { 0.0 } else { p.y },
        if p.z == 0.0 { 0.0 } else { p.z },
    )
}

/// Diagnostic codes for heart geometry validation.
#[derive(
    Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize, Deserialize, JsonSchema,
)]
#[serde(rename_all = "SCREAMING_SNAKE_CASE")]
pub enum DiagnosticCode {
    ScaleOutOfRange,
    NonWatertightSurface,
    NonManifoldGeometry,
    InvertedNormals,
    MissingRequiredTag,
    UntaggedFaces,
    SelfIntersectingTriangles,
    SelfIntersectionCheckIncomplete,
    PoorTriangleQuality,
}

/// Severity level for geometry diagnostics.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum DiagnosticSeverity {
    Error,
    Warning,
}

/// Actionable diagnostic entry with Blender remediation hint.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
pub struct ValidationDiagnostic {
    pub code: DiagnosticCode,
    pub severity: DiagnosticSeverity,
    pub message: String,
    pub blender_hint: String,
}

/// Overall validation outcome status.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ValidationStatus {
    Valid,
    NeedsRepair,
    Rejected,
}

/// Topology summary for a heart surface mesh.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct TopologySummary {
    pub vertices: usize,
    pub triangles: usize,
    pub connected_components: usize,
    pub watertight: bool,
    pub manifold: bool,
    pub open_boundary_edges: usize,
    pub non_manifold_edges: usize,
    pub non_manifold_vertices: usize,
    pub outward_normals: bool,
    /// Number detected; a lower bound when the traversal was incomplete.
    pub self_intersecting_pairs: usize,
    #[serde(default)]
    pub self_intersection_check_complete: bool,
    pub signed_volume_m3: f64,
}

/// Face count and surface area for a single semantic tag.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct RegionTagSummary {
    pub tag: CardiacSurfaceTag,
    pub triangles: usize,
    pub area_m2: f64,
}

impl RegionTagSummary {
    /// Region surface area as a `uom` SI [`Area`].
    pub fn area(&self) -> Area {
        Area::new::<uom::si::area::square_meter>(self.area_m2)
    }
}

/// Semantic tag inventory summary.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct TagSummary {
    pub required_present: Vec<CardiacSurfaceTag>,
    pub missing_required: Vec<CardiacSurfaceTag>,
    pub untagged_faces: usize,
    pub regions: Vec<RegionTagSummary>,
}

/// Axis-aligned bounding box in canonical metres.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct BoundingBoxMeters {
    pub min: [f64; 3],
    pub max: [f64; 3],
    pub extents: [f64; 3],
}

/// Anatomical sanity metrics computed from the validated cardiac surface.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct AnatomyMetrics {
    pub bounding_box_m: BoundingBoxMeters,
    pub myocardium_volume_ml: f64,
    pub lv_cavity_volume_ml: f64,
    pub rv_cavity_volume_ml: Option<f64>,
    pub mean_lv_wall_thickness_mm: f64,
    pub lv_endo_enclosed_in_epi: bool,
    pub rv_endo_enclosed_in_epi: Option<bool>,
}

impl AnatomyMetrics {
    /// Myocardium wall volume as a `uom` SI [`Volume`].
    pub fn myocardium_volume(&self) -> Volume {
        Volume::new::<uom::si::volume::cubic_meter>(self.myocardium_volume_ml * 1e-6)
    }

    /// Mean LV wall thickness as a `uom` SI [`Length`].
    pub fn mean_lv_wall_thickness(&self) -> Length {
        Length::new::<uom::si::length::meter>(self.mean_lv_wall_thickness_mm * 1e-3)
    }
}

/// Complete v1 heart geometry contract validation report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct HeartValidationReport {
    pub schema: String,
    pub status: ValidationStatus,
    pub model_id: String,
    pub persisted: bool,
    pub research_only: bool,
    pub clinical_validation: bool,
    pub coordinate_frame: String,
    pub topology: TopologySummary,
    pub tags: TagSummary,
    pub anatomy_metrics: AnatomyMetrics,
    pub diagnostics: Vec<ValidationDiagnostic>,
}

/// Strict pre-TetGen meshing readiness report.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize, JsonSchema)]
pub struct MeshingReadinessReport {
    pub model_id: String,
    pub ready: bool,
    pub min_angle_deg: f64,
    pub max_angle_deg: f64,
    pub max_aspect_ratio: f64,
    pub min_edge_m: f64,
    pub max_edge_m: f64,
    /// Number detected; a lower bound when the traversal was incomplete.
    pub self_intersecting_pairs: usize,
    #[serde(default)]
    pub self_intersection_check_complete: bool,
    pub diagnostics: Vec<ValidationDiagnostic>,
    pub research_only: bool,
    pub clinical_validation: bool,
}

/// Run the full multi-diagnostic, non-panicking validation gate on a [`TaggedTriangleMesh`].
pub fn validate_heart_model(mesh: &TaggedTriangleMesh) -> HeartValidationReport {
    analyze_heart_mesh(mesh, false).report
}

/// Run strict pre-TetGen meshing readiness checks on a [`TaggedTriangleMesh`].
pub fn check_meshing_readiness(mesh: &TaggedTriangleMesh) -> MeshingReadinessReport {
    analyze_heart_mesh(mesh, true).readiness
}

struct AnalysisOutcome {
    report: HeartValidationReport,
    readiness: MeshingReadinessReport,
}

struct CleanSubmesh {
    vertices: Vec<Point3<f64>>,
    triangles: Vec<[u32; 3]>,
    tags: Vec<Option<CardiacSurfaceTag>>,
}

struct QualityMetrics {
    degenerate_count: usize,
    severe_count: usize,
    moderate_count: usize,
    min_angle_deg: f64,
    max_angle_deg: f64,
    max_aspect_ratio: f64,
    min_edge_m: f64,
    max_edge_m: f64,
}

struct TopologyMetrics {
    connected_components: usize,
    watertight: bool,
    manifold: bool,
    open_boundary_edges: usize,
    non_manifold_edges: usize,
    non_manifold_vertices: usize,
    outward_normals: bool,
    signed_volume_m3: f64,
}

fn analyze_heart_mesh(mesh: &TaggedTriangleMesh, strict_meshing: bool) -> AnalysisOutcome {
    let max_work = mesh.triangles.len().saturating_mul(256).max(1_000_000);
    analyze_with_pair_budget(mesh, strict_meshing, max_work)
}

// Preserve multi-diagnostic feedback on small candidates. For a large, wholly
// untagged preview, semantic review is already required before meshing. Defer
// the expensive intersection traversal explicitly until it has meaningful tags.
const UNTAGGED_PREVIEW_FACE_LIMIT: usize = 32_768;

fn analyze_with_pair_budget(
    mesh: &TaggedTriangleMesh,
    strict_meshing: bool,
    max_work: usize,
) -> AnalysisOutcome {
    let model_id = mesh.canonical_model_hash();
    let bounding_box_m = compute_bounding_box(&mesh.vertices);
    let max_dim_m = bounding_box_m.extents[0]
        .max(bounding_box_m.extents[1])
        .max(bounding_box_m.extents[2]);

    let mut diagnostics = Vec::new();
    let mut fatal_rejection = false;

    // 1. Scale check
    if !mesh.triangles.is_empty()
        && (!max_dim_m.is_finite()
            || !(MIN_CARDIAC_EXTENT_M..=MAX_CARDIAC_EXTENT_M).contains(&max_dim_m))
    {
        fatal_rejection = true;
        let blender_hint = if (10.0..=500.0).contains(&max_dim_m) {
            format!(
                "Export appears to be in millimetres (max_dim_m = {max_dim_m:.3}). \
                 In Blender, set Scene Units to Meters (Unit Scale = 1.0), scale geometry by 0.001, \
                 and apply transforms (Ctrl+A -> Scale) before exporting .glb."
            )
        } else {
            format!(
                "Cardiac bounding box maximum extent is {max_dim_m:.4} m, outside expected \
                 [{MIN_CARDIAC_EXTENT_M} m, {MAX_CARDIAC_EXTENT_M} m]. Model in metres (1 Blender unit = 1 m) \
                 and apply transforms (Ctrl+A -> Scale)."
            )
        };
        diagnostics.push(ValidationDiagnostic {
            code: DiagnosticCode::ScaleOutOfRange,
            severity: DiagnosticSeverity::Error,
            message: format!(
                "Model bounding box maximum extent {max_dim_m:.4} m is outside expected cardiac range [{MIN_CARDIAC_EXTENT_M} m, {MAX_CARDIAC_EXTENT_M} m]."
            ),
            blender_hint,
        });
    }

    // 2. Degenerate triangle filtering & quality metrics
    let (clean, quality, tag_areas, tag_counts, untagged_faces) = filter_and_measure(mesh);

    if clean.triangles.is_empty() {
        fatal_rejection = true;
        if mesh.triangles.is_empty() {
            diagnostics.push(ValidationDiagnostic {
                code: DiagnosticCode::NonWatertightSurface,
                severity: DiagnosticSeverity::Error,
                message: "Mesh contains zero triangles.".to_string(),
                blender_hint: "Ensure a closed triangle mesh is selected and exported.".to_string(),
            });
        }
    }

    if quality.degenerate_count > 0 || quality.severe_count > 0 {
        diagnostics.push(ValidationDiagnostic {
            code: DiagnosticCode::PoorTriangleQuality,
            severity: DiagnosticSeverity::Error,
            message: format!(
                "Mesh has {} degenerate triangles and {} severe sliver triangles (min_angle={:.2} deg, max_aspect_ratio={:.2}).",
                quality.degenerate_count,
                quality.severe_count,
                quality.min_angle_deg,
                quality.max_aspect_ratio
            ),
            blender_hint: "Run Mesh -> Clean Up -> Degenerate Dissolve and Merge by Distance, then remesh or triangulate slivers cleanly before export.".to_string(),
        });
    } else if quality.moderate_count > 0 {
        let severity = if strict_meshing {
            DiagnosticSeverity::Error
        } else {
            DiagnosticSeverity::Warning
        };
        diagnostics.push(ValidationDiagnostic {
            code: DiagnosticCode::PoorTriangleQuality,
            severity,
            message: format!(
                "{} triangles fall below TetGen quality targets (min_angle={:.2} deg < 5.0 deg or max_aspect_ratio={:.2} > 20.0).",
                quality.moderate_count,
                quality.min_angle_deg,
                quality.max_aspect_ratio
            ),
            blender_hint: "Improve triangle regularity in Blender (Remesh modifier or Sculpt/Decimate cleanup) so all triangles have min angle >= 5 deg and aspect ratio <= 20 before tetrahedral meshing.".to_string(),
        });
    }

    // 3. Topology analyzer on clean submesh
    let topo = analyze_topology(&clean);

    if !clean.triangles.is_empty() {
        if topo.open_boundary_edges > 0 {
            diagnostics.push(ValidationDiagnostic {
                code: DiagnosticCode::NonWatertightSurface,
                severity: DiagnosticSeverity::Error,
                message: format!(
                    "Surface is not watertight: {} open boundary edges detected.",
                    topo.open_boundary_edges
                ),
                blender_hint: "Close open boundary loops (Blender: Select All by Trait -> Non Manifold, then Fill/Bridge Edge Loops).".to_string(),
            });
        } else if topo.connected_components > 1 {
            diagnostics.push(ValidationDiagnostic {
                code: DiagnosticCode::NonWatertightSurface,
                severity: DiagnosticSeverity::Error,
                message: format!(
                    "Surface has {} disconnected closed components; v1 requires a single connected myocardial shell.",
                    topo.connected_components
                ),
                blender_hint: "Expected a single connected watertight myocardial shell bridged at 'base'; disconnected shells detected. Join/bridge epi and lv_endo at base into one watertight shell.".to_string(),
            });
        }

        if topo.non_manifold_edges > 0 || topo.non_manifold_vertices > 0 {
            diagnostics.push(ValidationDiagnostic {
                code: DiagnosticCode::NonManifoldGeometry,
                severity: DiagnosticSeverity::Error,
                message: format!(
                    "Non-manifold geometry detected: {} non-manifold/duplicate-directed edges, {} non-manifold vertices.",
                    topo.non_manifold_edges, topo.non_manifold_vertices
                ),
                blender_hint: "Remove interior faces, duplicate edges, or pinched vertices (Blender: Merge by Distance, Delete Interior Faces).".to_string(),
            });
        }

        if topo.watertight && topo.manifold && !topo.outward_normals {
            diagnostics.push(ValidationDiagnostic {
                code: DiagnosticCode::InvertedNormals,
                severity: DiagnosticSeverity::Error,
                message: format!(
                    "Normals point inward (signed volume = {:.6e} m^3).",
                    topo.signed_volume_m3
                ),
                blender_hint: "Normals point inward (negative signed volume). In Blender Edit Mode: Select All (A) -> Mesh -> Normals -> Recalculate Outside (Shift+N).".to_string(),
            });
        }
    }

    // 4. Self-intersection check on clean submesh
    let (self_intersecting_pairs, incomplete_reason) = if clean.triangles.is_empty() {
        (0, Some("no usable triangles".to_string()))
    } else if clean.triangles.len() > UNTAGGED_PREVIEW_FACE_LIMIT
        && clean.tags.iter().all(Option::is_none)
    {
        (0, Some("deferred for large untagged preview".to_string()))
    } else {
        match TriangleMesh::new(clean.vertices.clone(), clean.triangles.clone()) {
            Ok(tm) => count_self_intersections(&tm, max_dim_m, max_work),
            Err(err) => (0, Some(err.to_string())),
        }
    };
    let self_intersection_check_complete = incomplete_reason.is_none();
    if let Some(reason) = incomplete_reason {
        diagnostics.push(ValidationDiagnostic {
            code: DiagnosticCode::SelfIntersectionCheckIncomplete,
            severity: DiagnosticSeverity::Error,
            message: format!(
                "Self-intersection check incomplete ({reason}); {self_intersecting_pairs} pair(s) detected before stopping."
            ),
            blender_hint: "Review the surface tags, remove duplicate or excessive geometry and resubmit the corrected mesh for a complete intersection check.".to_string(),
        });
    }

    if self_intersecting_pairs > 0 {
        diagnostics.push(ValidationDiagnostic {
            code: DiagnosticCode::SelfIntersectingTriangles,
            severity: DiagnosticSeverity::Error,
            message: format!(
                "{self_intersecting_pairs} self-intersecting non-shared triangle pair(s) detected."
            ),
            blender_hint: "Separate or remesh intersecting walls (Blender: Check Mesh -> Intersecting Faces in 3D-Print Toolbox, move epi/endo apart so wall thickness > 0).".to_string(),
        });
    }

    // 5. Semantic tags
    let mut required_present = Vec::new();
    let mut missing_required = Vec::new();
    for tag in CardiacSurfaceTag::REQUIRED_TAGS {
        if tag_counts[tag_idx(tag)] > 0 {
            required_present.push(tag);
        } else {
            missing_required.push(tag);
            diagnostics.push(ValidationDiagnostic {
                code: DiagnosticCode::MissingRequiredTag,
                severity: DiagnosticSeverity::Error,
                message: format!("Required surface tag '{}' is missing or has zero faces.", tag.as_str()),
                blender_hint: format!(
                    "Assign a Blender Material Slot (or Object/Node Name) named '{}' to the corresponding faces before exporting.",
                    tag.as_str()
                ),
            });
        }
    }

    let mut regions = Vec::new();
    for tag in CardiacSurfaceTag::ALL_TAGS {
        let count = tag_counts[tag_idx(tag)];
        if count > 0 {
            regions.push(RegionTagSummary {
                tag,
                triangles: count,
                area_m2: tag_areas[tag_idx(tag)],
            });
        }
    }

    if untagged_faces > 0 {
        diagnostics.push(ValidationDiagnostic {
            code: DiagnosticCode::UntaggedFaces,
            severity: DiagnosticSeverity::Error,
            message: format!(
                "{untagged_faces} face(s) lack a recognized cardiac surface tag."
            ),
            blender_hint: "Assign Blender Material Slots named epi, lv_endo, base (or optional rv_endo, scar, aorta, la, ra, mitral_ring, aortic_ring) to every face.".to_string(),
        });
    }

    // 6. Anatomy metrics & capped-Epi enclosure check
    let myocardium_volume_ml = if topo.watertight && topo.manifold && topo.outward_normals {
        topo.signed_volume_m3.max(0.0) * 1e6
    } else {
        0.0
    };

    let anatomy_metrics = compute_anatomy_metrics(
        &clean,
        &bounding_box_m,
        myocardium_volume_ml,
        &topo,
        &mut diagnostics,
    );

    // 7. Status classification
    let has_error = diagnostics
        .iter()
        .any(|d| d.severity == DiagnosticSeverity::Error);
    let status = if fatal_rejection {
        ValidationStatus::Rejected
    } else if has_error {
        ValidationStatus::NeedsRepair
    } else {
        ValidationStatus::Valid
    };

    let report = HeartValidationReport {
        schema: "heart-geometry-contract-v1".to_string(),
        status,
        model_id: model_id.clone(),
        persisted: false,
        research_only: true,
        clinical_validation: false,
        coordinate_frame: "canonical_z_up_m".to_string(),
        topology: TopologySummary {
            vertices: mesh.vertices.len(),
            triangles: mesh.triangles.len(),
            connected_components: topo.connected_components,
            watertight: topo.watertight,
            manifold: topo.manifold,
            open_boundary_edges: topo.open_boundary_edges,
            non_manifold_edges: topo.non_manifold_edges,
            non_manifold_vertices: topo.non_manifold_vertices,
            outward_normals: topo.outward_normals,
            self_intersecting_pairs,
            self_intersection_check_complete,
            signed_volume_m3: topo.signed_volume_m3,
        },
        tags: TagSummary {
            required_present,
            missing_required,
            untagged_faces,
            regions,
        },
        anatomy_metrics,
        diagnostics: diagnostics.clone(),
    };

    let ready = !fatal_rejection
        && !has_error
        && topo.watertight
        && topo.manifold
        && topo.outward_normals
        && self_intersection_check_complete
        && self_intersecting_pairs == 0;

    let readiness = MeshingReadinessReport {
        model_id,
        ready,
        min_angle_deg: quality.min_angle_deg,
        max_angle_deg: quality.max_angle_deg,
        max_aspect_ratio: quality.max_aspect_ratio,
        min_edge_m: quality.min_edge_m,
        max_edge_m: quality.max_edge_m,
        self_intersecting_pairs,
        self_intersection_check_complete,
        diagnostics,
        research_only: true,
        clinical_validation: false,
    };

    AnalysisOutcome { report, readiness }
}

const fn tag_idx(tag: CardiacSurfaceTag) -> usize {
    (tag.discriminant() - 1) as usize
}

fn compute_bounding_box(vertices: &[Point3<f64>]) -> BoundingBoxMeters {
    if vertices.is_empty() {
        return BoundingBoxMeters {
            min: [0.0; 3],
            max: [0.0; 3],
            extents: [0.0; 3],
        };
    }
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for p in vertices {
        for k in 0..3 {
            min[k] = min[k].min(p[k]);
            max[k] = max[k].max(p[k]);
        }
    }
    BoundingBoxMeters {
        min,
        max,
        extents: [max[0] - min[0], max[1] - min[1], max[2] - min[2]],
    }
}

fn filter_and_measure(
    mesh: &TaggedTriangleMesh,
) -> (CleanSubmesh, QualityMetrics, [f64; 10], [usize; 10], usize) {
    let mut clean_vertices = Vec::new();
    let mut clean_triangles = Vec::new();
    let mut clean_tags = Vec::new();
    let mut remap: HashMap<u32, u32> = HashMap::new();

    let mut degenerate_count = 0usize;
    let mut severe_count = 0usize;
    let mut moderate_count = 0usize;
    let mut min_angle_deg = f64::INFINITY;
    let mut max_angle_deg = 0.0_f64;
    let mut max_aspect_ratio = 0.0_f64;
    let mut min_edge_m = f64::INFINITY;
    let mut max_edge_m = 0.0_f64;

    let mut tag_areas = [0.0_f64; 10];
    let mut tag_counts = [0usize; 10];
    let mut untagged_faces = 0usize;

    for (&[ia, ib, ic], &tag) in mesh.triangles.iter().zip(mesh.face_tags.iter()) {
        if let Some(t) = tag {
            tag_counts[tag_idx(t)] += 1;
        } else {
            untagged_faces += 1;
        }

        let valid_indices = ia != ib
            && ib != ic
            && ia != ic
            && (ia as usize) < mesh.vertices.len()
            && (ib as usize) < mesh.vertices.len()
            && (ic as usize) < mesh.vertices.len();
        if !valid_indices {
            degenerate_count += 1;
            continue;
        }

        let a = mesh.vertices[ia as usize];
        let b = mesh.vertices[ib as usize];
        let c = mesh.vertices[ic as usize];
        let ab = b - a;
        let ac = c - a;
        let bc = c - b;
        let l0 = ab.norm();
        let l1 = bc.norm();
        let l2 = ac.norm();
        let cross_norm = ab.cross(&ac).norm();
        let area = 0.5 * cross_norm;

        if !area.is_finite() || area <= 1e-18 || cross_norm <= 1e-12 * l0 * l2 {
            degenerate_count += 1;
            continue;
        }

        if let Some(t) = tag {
            tag_areas[tag_idx(t)] += area;
        }

        let e_min = l0.min(l1).min(l2);
        let e_max = l0.max(l1).max(l2);
        let aspect_ratio = (e_max * e_max) / (2.0 * area);

        let angle_a = ab.cross(&ac).norm().atan2(ab.dot(&ac)).to_degrees();
        let angle_b = bc.cross(&(-ab)).norm().atan2(bc.dot(&(-ab))).to_degrees();
        let angle_c = (-ac)
            .cross(&(-bc))
            .norm()
            .atan2((-ac).dot(&(-bc)))
            .to_degrees();
        let tri_min_angle = angle_a.min(angle_b).min(angle_c);
        let tri_max_angle = angle_a.max(angle_b).max(angle_c);

        min_angle_deg = min_angle_deg.min(tri_min_angle);
        max_angle_deg = max_angle_deg.max(tri_max_angle);
        max_aspect_ratio = max_aspect_ratio.max(aspect_ratio);
        min_edge_m = min_edge_m.min(e_min);
        max_edge_m = max_edge_m.max(e_max);

        if tri_min_angle < 1.0 || aspect_ratio > 100.0 {
            severe_count += 1;
        } else if tri_min_angle < 5.0 || aspect_ratio > 20.0 {
            moderate_count += 1;
        }

        let mapped = [ia, ib, ic].map(|old| {
            *remap.entry(old).or_insert_with(|| {
                let id = clean_vertices.len() as u32;
                clean_vertices.push(mesh.vertices[old as usize]);
                id
            })
        });
        clean_triangles.push(mapped);
        clean_tags.push(tag);
    }

    if clean_triangles.is_empty() {
        min_angle_deg = 0.0;
        max_angle_deg = 0.0;
        max_aspect_ratio = 0.0;
        min_edge_m = 0.0;
        max_edge_m = 0.0;
    }

    (
        CleanSubmesh {
            vertices: clean_vertices,
            triangles: clean_triangles,
            tags: clean_tags,
        },
        QualityMetrics {
            degenerate_count,
            severe_count,
            moderate_count,
            min_angle_deg,
            max_angle_deg,
            max_aspect_ratio,
            min_edge_m,
            max_edge_m,
        },
        tag_areas,
        tag_counts,
        untagged_faces,
    )
}

fn analyze_topology(clean: &CleanSubmesh) -> TopologyMetrics {
    if clean.triangles.is_empty() {
        return TopologyMetrics {
            connected_components: 0,
            watertight: false,
            manifold: false,
            open_boundary_edges: 0,
            non_manifold_edges: 0,
            non_manifold_vertices: 0,
            outward_normals: false,
            signed_volume_m3: 0.0,
        };
    }

    let mut undirected_edges: HashMap<(u32, u32), Vec<usize>> = HashMap::new();
    let mut directed_counts: HashMap<(u32, u32), usize> = HashMap::new();
    let mut vertex_faces: Vec<Vec<usize>> = vec![Vec::new(); clean.vertices.len()];

    for (face_idx, &tri) in clean.triangles.iter().enumerate() {
        for v in tri {
            vertex_faces[v as usize].push(face_idx);
        }
        for k in 0..3 {
            let a = tri[k];
            let b = tri[(k + 1) % 3];
            *directed_counts.entry((a, b)).or_insert(0) += 1;
            let key = (a.min(b), a.max(b));
            undirected_edges.entry(key).or_default().push(face_idx);
        }
    }

    let mut open_boundary_edges = 0usize;
    let mut non_manifold_undirected = 0usize;
    let mut vertex_boundary_degree = vec![0usize; clean.vertices.len()];

    for (&(a, b), faces) in &undirected_edges {
        if faces.len() == 1 {
            open_boundary_edges += 1;
            vertex_boundary_degree[a as usize] += 1;
            vertex_boundary_degree[b as usize] += 1;
        } else if faces.len() > 2 {
            non_manifold_undirected += 1;
        }
    }

    let duplicate_directed = directed_counts.values().filter(|&&c| c > 1).count();
    let non_manifold_edges = non_manifold_undirected + duplicate_directed;

    // Connected vertex fans check
    let mut non_manifold_vertices = 0usize;
    for (v_idx, faces) in vertex_faces.iter().enumerate() {
        if faces.is_empty() {
            continue;
        }
        if vertex_boundary_degree[v_idx] > 2 {
            non_manifold_vertices += 1;
            continue;
        }
        let v = v_idx as u32;
        let mut seen = HashSet::with_capacity(faces.len());
        let mut queue = VecDeque::new();
        seen.insert(faces[0]);
        queue.push_back(faces[0]);
        while let Some(face) = queue.pop_front() {
            let tri = clean.triangles[face];
            for k in 0..3 {
                let a = tri[k];
                let b = tri[(k + 1) % 3];
                if a != v && b != v {
                    continue;
                }
                let key = (a.min(b), a.max(b));
                if let Some(adj_faces) = undirected_edges.get(&key) {
                    for &nbr in adj_faces {
                        if seen.insert(nbr) {
                            queue.push_back(nbr);
                        }
                    }
                }
            }
        }
        if seen.len() != faces.len() {
            non_manifold_vertices += 1;
        }
    }

    // Connected triangle components
    let mut visited = vec![false; clean.triangles.len()];
    let mut connected_components = 0usize;
    let mut queue = VecDeque::new();
    for start in 0..clean.triangles.len() {
        if visited[start] {
            continue;
        }
        connected_components += 1;
        visited[start] = true;
        queue.push_back(start);
        while let Some(face) = queue.pop_front() {
            let tri = clean.triangles[face];
            for k in 0..3 {
                let a = tri[k];
                let b = tri[(k + 1) % 3];
                let key = (a.min(b), a.max(b));
                if let Some(adj_faces) = undirected_edges.get(&key) {
                    for &nbr in adj_faces {
                        if !visited[nbr] {
                            visited[nbr] = true;
                            queue.push_back(nbr);
                        }
                    }
                }
            }
        }
    }

    let watertight = open_boundary_edges == 0 && connected_components == 1;
    let manifold = non_manifold_edges == 0 && non_manifold_vertices == 0;

    let signed_volume_m3 = if watertight && manifold {
        let origin = clean.vertices[0];
        clean
            .triangles
            .iter()
            .map(|t| {
                let [a, b, c] = t.map(|i| clean.vertices[i as usize] - origin);
                a.dot(&b.cross(&c)) / 6.0
            })
            .sum()
    } else {
        0.0
    };
    let outward_normals = watertight && manifold && signed_volume_m3 > 0.0;

    TopologyMetrics {
        connected_components,
        watertight,
        manifold,
        open_boundary_edges,
        non_manifold_edges,
        non_manifold_vertices,
        outward_normals,
        signed_volume_m3,
    }
}

fn count_self_intersections(
    mesh: &TriangleMesh,
    max_dim_m: f64,
    max_work: usize,
) -> (usize, Option<String>) {
    let scale = max_dim_m.max(1e-6);
    let tol = (scale * 1e-11).max(1e-12);
    let index = SurfaceIndex::new(mesh);
    let mut count = 0usize;

    let traversal = index.overlapping_pairs(tol, max_work, |fa, fb| {
        let ia = mesh.triangles()[fa];
        let ib = mesh.triangles()[fb];
        let pa = ia.map(|i| mesh.vertices()[i as usize]);
        let pb = ib.map(|i| mesh.vertices()[i as usize]);

        if (0..3).any(|k| {
            let min_a = pa[0][k].min(pa[1][k]).min(pa[2][k]);
            let max_a = pa[0][k].max(pa[1][k]).max(pa[2][k]);
            let min_b = pb[0][k].min(pb[1][k]).min(pb[2][k]);
            let max_b = pb[0][k].max(pb[1][k]).max(pb[2][k]);
            min_a > max_b + tol || min_b > max_a + tol
        }) {
            return Ok(());
        }

        let shared: Vec<u32> = ia.iter().copied().filter(|v| ib.contains(v)).collect();
        match shared.len() {
            0 if triangles_intersect_moeller(pa, pb, tol) => {
                count += 1;
            }
            2 => {
                // Shared-edge folded-back overlap test
                let na = (pa[1] - pa[0]).cross(&(pa[2] - pa[0])).normalize();
                let nb = (pb[1] - pb[0]).cross(&(pb[2] - pb[0])).normalize();
                if na.dot(&nb) < -1.0 + 1e-10 {
                    let u = mesh.vertices()[shared[0] as usize];
                    let v = mesh.vertices()[shared[1] as usize];
                    let edge_dir = (v - u).normalize();
                    let oa = ia
                        .iter()
                        .copied()
                        .find(|x| !shared.contains(x))
                        .map(|i| mesh.vertices()[i as usize]);
                    let ob = ib
                        .iter()
                        .copied()
                        .find(|x| !shared.contains(x))
                        .map(|i| mesh.vertices()[i as usize]);
                    if let (Some(wa), Some(wb)) = (oa, ob) {
                        let da = (wa - u) - edge_dir * (wa - u).dot(&edge_dir);
                        let db = (wb - u) - edge_dir * (wb - u).dot(&edge_dir);
                        if da.dot(&db) > 0.0 {
                            count += 1;
                        }
                    }
                }
            }
            1 => {
                // Opposite-edge piercing away from the single shared vertex
                let s = mesh.vertices()[shared[0] as usize];
                let min_dist = (scale * 1e-8).max(1e-10);
                let opposite_edge = |tri: [u32; 3]| -> Option<[Point3<f64>; 2]> {
                    let pos = tri.iter().position(|&x| x == shared[0])?;
                    Some([
                        mesh.vertices()[tri[(pos + 1) % 3] as usize],
                        mesh.vertices()[tri[(pos + 2) % 3] as usize],
                    ])
                };
                let hit = opposite_edge(ia).is_some_and(|[p0, p1]| {
                    segment_intersects_triangle_at(p0, p1, pb, tol)
                        .is_some_and(|hit| (hit - s).norm() > min_dist)
                }) || opposite_edge(ib).is_some_and(|[p0, p1]| {
                    segment_intersects_triangle_at(p0, p1, pa, tol)
                        .is_some_and(|hit| (hit - s).norm() > min_dist)
                });
                if hit {
                    count += 1;
                }
            }
            _ => {}
        }
        Ok(())
    });

    (count, traversal.err().map(|err| err.to_string()))
}

fn segment_intersects_triangle_at(
    p0: Point3<f64>,
    p1: Point3<f64>,
    tri: [Point3<f64>; 3],
    tol: f64,
) -> Option<Point3<f64>> {
    let e1 = tri[1] - tri[0];
    let e2 = tri[2] - tri[0];
    let d = p1 - p0;
    let len = d.norm();
    if len <= tol {
        return None;
    }
    let pvec = d.cross(&e2);
    let det = e1.dot(&pvec);
    if det.abs() <= 1e-12 * len * e1.norm() * e2.norm() {
        return None;
    }
    let inv_det = 1.0 / det;
    let tvec = p0 - tri[0];
    let u = tvec.dot(&pvec) * inv_det;
    if !(-1e-9..=1.0 + 1e-9).contains(&u) {
        return None;
    }
    let qvec = tvec.cross(&e1);
    let v = d.dot(&qvec) * inv_det;
    if v < -1e-9 || u + v > 1.0 + 1e-9 {
        return None;
    }
    let t = e2.dot(&qvec) * inv_det;
    if (-1e-9..=1.0 + 1e-9).contains(&t) {
        Some(p0 + d * t.clamp(0.0, 1.0))
    } else {
        None
    }
}

/// Möller (1997) triangle-triangle intersection test for non-shared triangles,
/// including coplanar 2D triangle overlap.
fn triangles_intersect_moeller(a: [Point3<f64>; 3], b: [Point3<f64>; 3], tol: f64) -> bool {
    let na = (a[1] - a[0]).cross(&(a[2] - a[0])).normalize();
    let nb = (b[1] - b[0]).cross(&(b[2] - b[0])).normalize();

    let da = a.map(|p| (p - b[0]).dot(&nb));
    if da.iter().all(|&d| d > tol) || da.iter().all(|&d| d < -tol) {
        return false;
    }

    let db = b.map(|p| (p - a[0]).dot(&na));
    if db.iter().all(|&d| d > tol) || db.iter().all(|&d| d < -tol) {
        return false;
    }

    let dir = na.cross(&nb);
    let dir_norm = dir.norm();
    if dir_norm <= 1e-9 {
        // Coplanar (since we passed plane distance checks above)
        return coplanar_triangles_intersect(a, b, na, tol);
    }

    let axis = dir / dir_norm;
    let interval_a = plane_cross_interval(a, da, axis, tol);
    let interval_b = plane_cross_interval(b, db, axis, tol);
    match (interval_a, interval_b) {
        (Some((a0, a1)), Some((b0, b1))) => a0 <= b1 + tol && b0 <= a1 + tol,
        _ => false,
    }
}

fn plane_cross_interval(
    tri: [Point3<f64>; 3],
    d: [f64; 3],
    axis: Vector3<f64>,
    tol: f64,
) -> Option<(f64, f64)> {
    let mut min_t = f64::INFINITY;
    let mut max_t = f64::NEG_INFINITY;
    let mut any = false;

    for i in 0..3 {
        if d[i].abs() <= tol {
            let t = tri[i].coords.dot(&axis);
            min_t = min_t.min(t);
            max_t = max_t.max(t);
            any = true;
        }
        let j = (i + 1) % 3;
        if (d[i] > tol && d[j] < -tol) || (d[i] < -tol && d[j] > tol) {
            let frac = d[i] / (d[i] - d[j]);
            let p = tri[i] + (tri[j] - tri[i]) * frac;
            let t = p.coords.dot(&axis);
            min_t = min_t.min(t);
            max_t = max_t.max(t);
            any = true;
        }
    }

    any.then_some((min_t, max_t))
}

fn coplanar_triangles_intersect(
    a: [Point3<f64>; 3],
    b: [Point3<f64>; 3],
    n: Vector3<f64>,
    tol: f64,
) -> bool {
    let axis = (0..3)
        .max_by(|&i, &j| n[i].abs().total_cmp(&n[j].abs()))
        .unwrap_or(0);
    let u = (axis + 1) % 3;
    let v = (axis + 2) % 3;

    let proj = |p: Point3<f64>| [p[u], p[v]];
    let pa = a.map(proj);
    let pb = b.map(proj);

    if pa.iter().any(|&p| point_in_tri_2d(p, pb, tol))
        || pb.iter().any(|&p| point_in_tri_2d(p, pa, tol))
    {
        return true;
    }

    for i in 0..3 {
        let a0 = pa[i];
        let a1 = pa[(i + 1) % 3];
        for j in 0..3 {
            let b0 = pb[j];
            let b1 = pb[(j + 1) % 3];
            if segments_intersect_2d(a0, a1, b0, b1, tol) {
                return true;
            }
        }
    }
    false
}

fn orient_2d(a: [f64; 2], b: [f64; 2], c: [f64; 2]) -> f64 {
    (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
}

fn point_in_tri_2d(p: [f64; 2], tri: [[f64; 2]; 3], tol: f64) -> bool {
    let s0 = orient_2d(tri[0], tri[1], p);
    let s1 = orient_2d(tri[1], tri[2], p);
    let s2 = orient_2d(tri[2], tri[0], p);
    let l0 = ((tri[1][0] - tri[0][0]).hypot(tri[1][1] - tri[0][1])).max(1e-12);
    let l1 = ((tri[2][0] - tri[1][0]).hypot(tri[2][1] - tri[1][1])).max(1e-12);
    let l2 = ((tri[0][0] - tri[2][0]).hypot(tri[0][1] - tri[2][1])).max(1e-12);
    let pos = s0 >= -tol * l0 && s1 >= -tol * l1 && s2 >= -tol * l2;
    let neg = s0 <= tol * l0 && s1 <= tol * l1 && s2 <= tol * l2;
    pos || neg
}

fn segments_intersect_2d(a0: [f64; 2], a1: [f64; 2], b0: [f64; 2], b1: [f64; 2], tol: f64) -> bool {
    if a0[0].max(a1[0]) + tol < b0[0].min(b1[0])
        || b0[0].max(b1[0]) + tol < a0[0].min(a1[0])
        || a0[1].max(a1[1]) + tol < b0[1].min(b1[1])
        || b0[1].max(b1[1]) + tol < a0[1].min(a1[1])
    {
        return false;
    }
    let la = (a1[0] - a0[0]).hypot(a1[1] - a0[1]).max(1e-12);
    let lb = (b1[0] - b0[0]).hypot(b1[1] - b0[1]).max(1e-12);
    let o1 = orient_2d(a0, a1, b0);
    let o2 = orient_2d(a0, a1, b1);
    let o3 = orient_2d(b0, b1, a0);
    let o4 = orient_2d(b0, b1, a1);
    ((o1 <= tol * la && o2 >= -tol * la) || (o1 >= -tol * la && o2 <= tol * la))
        && ((o3 <= tol * lb && o4 >= -tol * lb) || (o3 >= -tol * lb && o4 <= tol * lb))
}

struct SubmeshExtract {
    vertices: Vec<Point3<f64>>,
    triangles: Vec<[u32; 3]>,
    triangle_mesh: TriangleMesh,
    capped_half_edge: Option<HalfEdgeMesh>,
    boundary_vertices: HashSet<u32>,
}

fn extract_and_cap_tag(clean: &CleanSubmesh, target: CardiacSurfaceTag) -> Option<SubmeshExtract> {
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let mut remap: HashMap<u32, u32> = HashMap::new();

    for (&tri, &tag) in clean.triangles.iter().zip(clean.tags.iter()) {
        if tag != Some(target) {
            continue;
        }
        let mapped = tri.map(|old| {
            *remap.entry(old).or_insert_with(|| {
                let id = vertices.len() as u32;
                vertices.push(clean.vertices[old as usize]);
                id
            })
        });
        triangles.push(mapped);
    }

    if triangles.is_empty()
        || !vertices
            .iter()
            .all(|p| p.coords.iter().all(|v| v.abs() <= 1e6))
    {
        return None;
    }

    let triangle_mesh = TriangleMesh::new(vertices.clone(), triangles.clone()).ok()?;

    // Trace open boundary loops directly on the submesh so non-manifold failures don't panic
    let mut directed: HashSet<(u32, u32)> = HashSet::new();
    for &tri in &triangles {
        for k in 0..3 {
            if !directed.insert((tri[k], tri[(k + 1) % 3])) {
                return Some(SubmeshExtract {
                    vertices,
                    triangles,
                    triangle_mesh,
                    capped_half_edge: None,
                    boundary_vertices: HashSet::new(),
                });
            }
        }
    }

    let mut boundary_out: HashMap<u32, u32> = HashMap::new();
    let mut boundary_in: HashSet<u32> = HashSet::new();
    let mut boundary_vertices = HashSet::new();
    let mut boundary_ok = true;

    for &(u, v) in &directed {
        if !directed.contains(&(v, u)) {
            boundary_vertices.insert(u);
            boundary_vertices.insert(v);
            if boundary_out.insert(u, v).is_some() || !boundary_in.insert(v) {
                boundary_ok = false;
            }
        }
    }

    if !boundary_ok {
        return Some(SubmeshExtract {
            vertices,
            triangles,
            triangle_mesh,
            capped_half_edge: None,
            boundary_vertices,
        });
    }

    let mut capped_vertices = vertices.clone();
    let mut capped_triangles = triangles.clone();
    let mut remaining = boundary_out;
    while let Some(&start) = remaining.keys().min() {
        let mut ring = Vec::new();
        let mut current = start;
        loop {
            ring.push(current);
            let Some(next) = remaining.remove(&current) else {
                boundary_ok = false;
                break;
            };
            current = next;
            if current == start {
                break;
            }
        }
        if !boundary_ok || ring.len() < 3 {
            boundary_ok = false;
            break;
        }
        let mut sum = Vector3::zeros();
        for &idx in &ring {
            sum += capped_vertices[idx as usize].coords;
        }
        let centroid = Point3::from(sum / (ring.len() as f64));
        let centroid_idx = capped_vertices.len() as u32;
        capped_vertices.push(centroid);
        for k in 0..ring.len() {
            let u = ring[k];
            let v = ring[(k + 1) % ring.len()];
            // Submesh boundary edge is u -> v; cap triangle uses v -> u -> centroid
            // so twin edges match consistently.
            capped_triangles.push([v, u, centroid_idx]);
        }
    }

    let capped_half_edge = if boundary_ok {
        TriangleMesh::new(capped_vertices, capped_triangles)
            .ok()
            .and_then(|tm| HalfEdgeMesh::new(tm).ok())
            .filter(|he| he.is_closed())
    } else {
        None
    };

    Some(SubmeshExtract {
        vertices,
        triangles,
        triangle_mesh,
        capped_half_edge,
        boundary_vertices,
    })
}

fn compute_anatomy_metrics(
    clean: &CleanSubmesh,
    bounding_box_m: &BoundingBoxMeters,
    myocardium_volume_ml: f64,
    topo: &TopologyMetrics,
    diagnostics: &mut Vec<ValidationDiagnostic>,
) -> AnatomyMetrics {
    let epi_opt = extract_and_cap_tag(clean, CardiacSurfaceTag::Epi);
    let lv_opt = extract_and_cap_tag(clean, CardiacSurfaceTag::LvEndo);
    let rv_opt = extract_and_cap_tag(clean, CardiacSurfaceTag::RvEndo);

    let lv_raw_volume_ml = lv_opt
        .as_ref()
        .and_then(|lv| lv.capped_half_edge.as_ref())
        .and_then(|he| he.signed_volume_m3().ok())
        .map(|vol| -vol * 1e6)
        .unwrap_or(0.0);
    let lv_cavity_volume_ml = lv_raw_volume_ml.max(0.0);

    let rv_raw_volume_ml = rv_opt.as_ref().map(|rv| {
        rv.capped_half_edge
            .as_ref()
            .and_then(|he| he.signed_volume_m3().ok())
            .map(|vol| -vol * 1e6)
            .unwrap_or(0.0)
    });
    let rv_cavity_volume_ml = rv_raw_volume_ml.map(|v| v.max(0.0));

    let epi_index = epi_opt
        .as_ref()
        .map(|epi| SurfaceIndex::new(&epi.triangle_mesh));

    let mean_lv_wall_thickness_mm = match (&epi_index, &lv_opt) {
        (Some(epi_idx), Some(lv)) if !lv.triangles.is_empty() => {
            let mut sum_m = 0.0;
            let mut count = 0usize;
            for &tri in &lv.triangles {
                let centroid = Point3::from(
                    (lv.vertices[tri[0] as usize].coords
                        + lv.vertices[tri[1] as usize].coords
                        + lv.vertices[tri[2] as usize].coords)
                        / 3.0,
                );
                if let Ok(closest) = epi_idx.closest_point(centroid) {
                    sum_m += closest.distance_m;
                    count += 1;
                }
            }
            if count > 0 {
                (sum_m / count as f64) * 1000.0
            } else {
                0.0
            }
        }
        _ => 0.0,
    };

    let capped_epi_bundle = epi_opt.as_ref().and_then(|epi| {
        let he = epi.capped_half_edge.as_ref()?;
        let vol = he.signed_volume_m3().ok()?;
        if vol <= 0.0 {
            return None;
        }
        let idx = SurfaceIndex::new(he.mesh());
        let bbox = compute_bounding_box(&epi.vertices);
        Some((he, idx, bbox))
    });

    let check_cavity_enclosed = |cavity: &SubmeshExtract, raw_vol_ml: f64| -> bool {
        let (Some((capped_epi_he, capped_epi_idx, epi_bbox)), Some(epi_surf_idx)) =
            (&capped_epi_bundle, &epi_index)
        else {
            return false;
        };
        if myocardium_volume_ml <= 0.0 || raw_vol_ml <= 0.0 {
            return false;
        }

        // 1. Cavity bounding box lies within Epi bounding box (1e-4 m tolerance)
        let cav_bbox = compute_bounding_box(&cavity.vertices);
        for k in 0..3 {
            if cav_bbox.min[k] < epi_bbox.min[k] - 1e-4 || cav_bbox.max[k] > epi_bbox.max[k] + 1e-4
            {
                return false;
            }
        }

        // 2. Mean wall distance to Epi > 0.2 mm (0.0002 m)
        let mut dist_sum = 0.0;
        let mut dist_count = 0usize;
        for &tri in &cavity.triangles {
            let centroid = Point3::from(
                (cavity.vertices[tri[0] as usize].coords
                    + cavity.vertices[tri[1] as usize].coords
                    + cavity.vertices[tri[2] as usize].coords)
                    / 3.0,
            );
            if let Ok(closest) = epi_surf_idx.closest_point(centroid) {
                dist_sum += closest.distance_m;
                dist_count += 1;
            }
        }
        if dist_count == 0 || (dist_sum / dist_count as f64) <= 0.0002 {
            return false;
        }

        // 3. Non-rim interior cavity vertices and non-rim centroids test inside capped_epi
        let mut tested_any = false;
        for (idx, &pt) in cavity.vertices.iter().enumerate() {
            if cavity.boundary_vertices.contains(&(idx as u32)) {
                continue;
            }
            tested_any = true;
            if !capped_epi_idx.contains(capped_epi_he, pt).unwrap_or(false) {
                return false;
            }
        }
        for &tri in &cavity.triangles {
            let has_interior = tri.iter().any(|v| !cavity.boundary_vertices.contains(v));
            if tested_any && !has_interior {
                continue;
            }
            let centroid = Point3::from(
                (cavity.vertices[tri[0] as usize].coords
                    + cavity.vertices[tri[1] as usize].coords
                    + cavity.vertices[tri[2] as usize].coords)
                    / 3.0,
            );
            tested_any = true;
            if !capped_epi_idx
                .contains(capped_epi_he, centroid)
                .unwrap_or(false)
            {
                return false;
            }
        }
        tested_any
    };

    let lv_endo_enclosed_in_epi = lv_opt
        .as_ref()
        .is_some_and(|lv| check_cavity_enclosed(lv, lv_raw_volume_ml));

    let rv_endo_enclosed_in_epi = rv_opt
        .as_ref()
        .zip(rv_raw_volume_ml)
        .map(|(rv, rv_vol)| check_cavity_enclosed(rv, rv_vol));

    // Deterministic diagnostic when both Epi and cavity tags are present yet enclosure fails
    let lv_enclosure_failed = epi_opt.is_some() && lv_opt.is_some() && !lv_endo_enclosed_in_epi;
    let rv_enclosure_failed = epi_opt.is_some() && rv_endo_enclosed_in_epi == Some(false);

    if lv_enclosure_failed || rv_enclosure_failed {
        let negative_volume = (topo.watertight && topo.manifold && topo.signed_volume_m3 <= 0.0)
            || (lv_opt.is_some() && lv_raw_volume_ml <= 0.0)
            || rv_raw_volume_ml.is_some_and(|v| v <= 0.0);

        if negative_volume {
            if !diagnostics
                .iter()
                .any(|d| d.code == DiagnosticCode::InvertedNormals)
            {
                diagnostics.push(ValidationDiagnostic {
                    code: DiagnosticCode::InvertedNormals,
                    severity: DiagnosticSeverity::Error,
                    message: format!(
                        "Endocardial cavity orientation appears inverted (lv_cavity_volume_ml={lv_raw_volume_ml:.3}, signed_volume_m3={:.6e}).",
                        topo.signed_volume_m3
                    ),
                    blender_hint: "Cavity normals are inverted relative to the myocardial outward normal. In Blender Edit Mode: Select All (A) -> Mesh -> Normals -> Recalculate Outside (Shift+N).".to_string(),
                });
            }
        } else if !diagnostics
            .iter()
            .any(|d| d.code == DiagnosticCode::NonWatertightSurface)
        {
            diagnostics.push(ValidationDiagnostic {
                code: DiagnosticCode::NonWatertightSurface,
                severity: DiagnosticSeverity::Error,
                message: "Endocardial cavity is not cleanly enclosed within epicardial wall 'epi'.".to_string(),
                blender_hint: "Ensure lv_endo (and rv_endo if present) lies strictly inside epi with positive wall thickness (> 0.2 mm) and meets 'base' cleanly along closed basal rims.".to_string(),
            });
        }
    }

    AnatomyMetrics {
        bounding_box_m: bounding_box_m.clone(),
        myocardium_volume_ml,
        lv_cavity_volume_ml,
        rv_cavity_volume_ml,
        mean_lv_wall_thickness_mm,
        lv_endo_enclosed_in_epi,
        rv_endo_enclosed_in_epi,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Build a canonical closed truncated-ellipsoid LV shell in canonical Z-up metres:
    /// `epi` outer cup, `lv_endo` inner cup, `base` flat annulus at `z = z_base`.
    fn make_canonical_lv_shell(
        outer_rx: f64,
        outer_rz: f64,
        inner_rx: f64,
        inner_rz: f64,
        n_theta: usize,
        n_phi: usize,
        invert_all: bool,
    ) -> TaggedTriangleMesh {
        let phi_max: f64 = 1.95; // apex at -r_z, base at +z_base
        // Parametrization: phi in [0, phi_max], phi=0 is apex (0, 0, -rz), phi=phi_max is basal rim.
        let z_base = -outer_rz * phi_max.cos();
        let inner_phi_max = (-z_base / inner_rz).clamp(-0.99, 0.99).acos();

        let mut vertices = Vec::new();
        let mut triangles = Vec::new();
        let mut face_tags = Vec::new();

        // Outer epi surface: apex + rings
        let epi_apex = 0u32;
        vertices.push(Point3::new(0.0, 0.0, -outer_rz));
        let mut epi_rings = Vec::with_capacity(n_phi);
        for p in 1..=n_phi {
            let phi = phi_max * (p as f64) / (n_phi as f64);
            let r = outer_rx * phi.sin();
            let z = -outer_rz * phi.cos();
            let start = vertices.len() as u32;
            for t in 0..n_theta {
                let theta = 2.0 * std::f64::consts::PI * (t as f64) / (n_theta as f64);
                vertices.push(Point3::new(r * theta.cos(), r * theta.sin(), z));
            }
            epi_rings.push(start);
        }

        // Epi apex fan (outward normal points downward / outward)
        let ring0 = epi_rings[0];
        for t in 0..n_theta {
            let t_next = (t + 1) % n_theta;
            triangles.push([epi_apex, ring0 + t_next as u32, ring0 + t as u32]);
            face_tags.push(Some(CardiacSurfaceTag::Epi));
        }
        // Epi quads
        for p in 0..n_phi - 1 {
            let r0 = epi_rings[p];
            let r1 = epi_rings[p + 1];
            for t in 0..n_theta {
                let tn = (t + 1) % n_theta;
                let a = r0 + t as u32;
                let b = r0 + tn as u32;
                let c = r1 + tn as u32;
                let d = r1 + t as u32;
                triangles.push([a, b, c]);
                face_tags.push(Some(CardiacSurfaceTag::Epi));
                triangles.push([a, c, d]);
                face_tags.push(Some(CardiacSurfaceTag::Epi));
            }
        }

        // Inner lv_endo surface: outward myocardial normal points INTO cavity (inward)
        let lv_apex = vertices.len() as u32;
        vertices.push(Point3::new(0.0, 0.0, -inner_rz));
        let mut lv_rings = Vec::with_capacity(n_phi);
        for p in 1..=n_phi {
            let phi = inner_phi_max * (p as f64) / (n_phi as f64);
            let r = inner_rx * phi.sin();
            let z = if p == n_phi {
                z_base
            } else {
                -inner_rz * phi.cos()
            };
            let start = vertices.len() as u32;
            for t in 0..n_theta {
                let theta = 2.0 * std::f64::consts::PI * (t as f64) / (n_theta as f64);
                vertices.push(Point3::new(r * theta.cos(), r * theta.sin(), z));
            }
            lv_rings.push(start);
        }

        // LV apex fan (reversed winding vs epi so normal points into cavity)
        let lring0 = lv_rings[0];
        for t in 0..n_theta {
            let t_next = (t + 1) % n_theta;
            triangles.push([lv_apex, lring0 + t as u32, lring0 + t_next as u32]);
            face_tags.push(Some(CardiacSurfaceTag::LvEndo));
        }
        for p in 0..n_phi - 1 {
            let r0 = lv_rings[p];
            let r1 = lv_rings[p + 1];
            for t in 0..n_theta {
                let tn = (t + 1) % n_theta;
                let a = r0 + t as u32;
                let b = r0 + tn as u32;
                let c = r1 + tn as u32;
                let d = r1 + t as u32;
                triangles.push([a, c, b]);
                face_tags.push(Some(CardiacSurfaceTag::LvEndo));
                triangles.push([a, d, c]);
                face_tags.push(Some(CardiacSurfaceTag::LvEndo));
            }
        }

        // Base annulus bridging epi top ring (outward normal +Z) to lv top ring
        let epi_top = epi_rings[n_phi - 1];
        let lv_top = lv_rings[n_phi - 1];
        for t in 0..n_theta {
            let tn = (t + 1) % n_theta;
            let eo0 = epi_top + t as u32;
            let eo1 = epi_top + tn as u32;
            let li0 = lv_top + t as u32;
            let li1 = lv_top + tn as u32;
            // (li0, eo0, eo1) has normal (eo0 - li0) x (eo1 - li0) pointing +Z
            triangles.push([li0, eo0, eo1]);
            face_tags.push(Some(CardiacSurfaceTag::Base));
            triangles.push([li0, eo1, li1]);
            face_tags.push(Some(CardiacSurfaceTag::Base));
        }

        if invert_all {
            for tri in &mut triangles {
                tri.swap(1, 2);
            }
        }

        TaggedTriangleMesh::from_raw_parts(vertices, triangles, face_tags).expect("valid raw parts")
    }

    #[test]
    fn blender_name_mapping_handles_suffixes_and_separators() {
        assert_eq!(
            CardiacSurfaceTag::from_blender_name("epi"),
            Some(CardiacSurfaceTag::Epi)
        );
        assert_eq!(
            CardiacSurfaceTag::from_blender_name("  LV-Endo.001 "),
            Some(CardiacSurfaceTag::LvEndo)
        );
        assert_eq!(
            CardiacSurfaceTag::from_blender_name("Mitral Ring.012"),
            Some(CardiacSurfaceTag::MitralRing)
        );
        assert_eq!(
            CardiacSurfaceTag::from_blender_name("AORTIC-RING"),
            Some(CardiacSurfaceTag::AorticRing)
        );
        assert_eq!(
            CardiacSurfaceTag::from_blender_name("rv_endo.000"),
            Some(CardiacSurfaceTag::RvEndo)
        );
        assert_eq!(CardiacSurfaceTag::from_blender_name("epi."), None);
        assert_eq!(CardiacSurfaceTag::from_blender_name("Material.001"), None);
    }

    #[test]
    fn canonical_lv_shell_validates_cleanly_with_uom_metrics() {
        let mesh = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 24, 10, false);
        let report = validate_heart_model(&mesh);
        assert_eq!(report.schema, "heart-geometry-contract-v1");
        assert_eq!(
            report.status,
            ValidationStatus::Valid,
            "{:?}",
            report.diagnostics
        );
        assert!(report.model_id.starts_with("sha256:"));
        assert_eq!(report.model_id.len(), 7 + 64);
        assert!(report.research_only);
        assert!(!report.clinical_validation);
        assert!(!report.persisted);
        assert_eq!(report.coordinate_frame, "canonical_z_up_m");

        assert!(report.topology.watertight);
        assert!(report.topology.manifold);
        assert!(report.topology.outward_normals);
        assert_eq!(report.topology.connected_components, 1);
        assert_eq!(report.topology.open_boundary_edges, 0);
        assert_eq!(report.topology.non_manifold_edges, 0);
        assert_eq!(report.topology.non_manifold_vertices, 0);
        assert_eq!(report.topology.self_intersecting_pairs, 0);
        assert!(report.topology.self_intersection_check_complete);

        assert_eq!(
            report.tags.missing_required,
            Vec::<CardiacSurfaceTag>::new()
        );
        assert_eq!(report.tags.untagged_faces, 0);

        assert!(report.anatomy_metrics.myocardium_volume_ml > 50.0);
        assert!(report.anatomy_metrics.lv_cavity_volume_ml > 30.0);
        assert!(report.anatomy_metrics.mean_lv_wall_thickness_mm > 5.0);
        assert!(report.anatomy_metrics.lv_endo_enclosed_in_epi);
        assert_eq!(report.anatomy_metrics.rv_endo_enclosed_in_epi, None);

        // uom accessors match serialized scalar fields
        let vol_m3 = report
            .anatomy_metrics
            .myocardium_volume()
            .get::<uom::si::volume::cubic_meter>();
        assert!((vol_m3 * 1e6 - report.anatomy_metrics.myocardium_volume_ml).abs() < 1e-12);
        let thick_m = report
            .anatomy_metrics
            .mean_lv_wall_thickness()
            .get::<uom::si::length::meter>();
        assert!(
            (thick_m * 1000.0 - report.anatomy_metrics.mean_lv_wall_thickness_mm).abs() < 1e-12
        );

        let readiness = check_meshing_readiness(&mesh);
        assert!(readiness.ready, "{:?}", readiness.diagnostics);
        assert!(readiness.min_angle_deg >= 5.0);
        assert!(readiness.max_aspect_ratio <= 20.0);

        // Exact JSON schema shape
        let json = serde_json::to_value(&report).expect("serialize report");
        assert_eq!(json["schema"], "heart-geometry-contract-v1");
        assert_eq!(json["status"], "valid");
        assert_eq!(json["research_only"], true);
        assert_eq!(json["clinical_validation"], false);
    }

    #[test]
    fn canonical_model_hash_normalizes_negative_zero() {
        let m1 = TaggedTriangleMesh::from_raw_parts(
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.05, 0.0, 0.0),
                Point3::new(0.0, 0.05, 0.0),
            ],
            vec![[0, 1, 2]],
            vec![Some(CardiacSurfaceTag::Epi)],
        )
        .unwrap();
        let m2 = TaggedTriangleMesh::from_raw_parts(
            vec![
                Point3::new(-0.0, -0.0, -0.0),
                Point3::new(0.05, -0.0, 0.0),
                Point3::new(-0.0, 0.05, -0.0),
            ],
            vec![[0, 1, 2]],
            vec![Some(CardiacSurfaceTag::Epi)],
        )
        .unwrap();
        assert_eq!(m1.canonical_model_hash(), m2.canonical_model_hash());
    }

    #[test]
    fn rejects_mm_scale_with_explicit_blender_hint() {
        let mut mesh = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 16, 6, false);
        for v in &mut mesh.vertices {
            *v *= 1000.0;
        }
        let report = validate_heart_model(&mesh);
        assert_eq!(report.status, ValidationStatus::Rejected);
        let scale_diag = report
            .diagnostics
            .iter()
            .find(|d| d.code == DiagnosticCode::ScaleOutOfRange)
            .expect("SCALE_OUT_OF_RANGE diagnostic");
        assert!(scale_diag.blender_hint.contains("millimetres"));
        assert!(scale_diag.blender_hint.contains("0.001"));
    }

    #[test]
    fn detects_inverted_normals_open_boundary_missing_tag_and_untagged_faces() {
        let mut mesh = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 16, 6, true);
        // Drop one base triangle to create an open boundary + untag a face + remove Base tag completely
        mesh.triangles.pop();
        mesh.face_tags.pop();
        for tag in &mut mesh.face_tags {
            if *tag == Some(CardiacSurfaceTag::Base) {
                *tag = None;
            }
        }
        let report = validate_heart_model(&mesh);
        assert_eq!(report.status, ValidationStatus::NeedsRepair);
        let codes: HashSet<DiagnosticCode> = report.diagnostics.iter().map(|d| d.code).collect();
        assert!(codes.contains(&DiagnosticCode::NonWatertightSurface));
        assert!(codes.contains(&DiagnosticCode::MissingRequiredTag));
        assert!(codes.contains(&DiagnosticCode::UntaggedFaces));
        assert!(!report.topology.watertight);
        assert!(!report.topology.outward_normals);
        assert!(
            report
                .diagnostics
                .iter()
                .all(|d| !d.blender_hint.trim().is_empty())
        );

        // Inverted normals alone on closed manifold shell
        let inverted = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 16, 6, true);
        let inv_report = validate_heart_model(&inverted);
        assert_eq!(inv_report.status, ValidationStatus::NeedsRepair);
        assert!(
            inv_report
                .diagnostics
                .iter()
                .any(|d| d.code == DiagnosticCode::InvertedNormals)
        );
    }

    #[test]
    fn detects_lv_protruding_outside_epi_and_non_manifold_edge() {
        // Inner cavity radius larger than outer epi -> protrudes outside epi!
        let bad_enclosure = make_canonical_lv_shell(0.030, 0.060, 0.045, 0.080, 16, 6, false);
        let report = validate_heart_model(&bad_enclosure);
        assert_eq!(report.status, ValidationStatus::NeedsRepair);
        assert!(!report.anatomy_metrics.lv_endo_enclosed_in_epi);
        assert!(report.diagnostics.iter().any(|d| {
            matches!(
                d.code,
                DiagnosticCode::NonWatertightSurface
                    | DiagnosticCode::InvertedNormals
                    | DiagnosticCode::SelfIntersectingTriangles
            )
        }));

        // Non-manifold edge: add an interior fin triangle sharing an edge
        let mut nm = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 12, 5, false);
        let [a, b, _] = nm.triangles[0];
        let c = nm.triangles[nm.triangles.len() - 1][2];
        nm.triangles.push([a, b, c]);
        nm.face_tags.push(Some(CardiacSurfaceTag::Epi));
        let nm_report = validate_heart_model(&nm);
        assert_eq!(nm_report.status, ValidationStatus::NeedsRepair);
        assert!(!nm_report.topology.manifold);
        assert!(
            nm_report
                .diagnostics
                .iter()
                .any(|d| d.code == DiagnosticCode::NonManifoldGeometry)
        );
    }

    #[test]
    fn counts_multiple_self_intersections_and_handles_degenerate_triangles_without_panic() {
        let mut mesh = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 12, 5, false);
        // Add a zero-area degenerate triangle and two crossing disconnected triangles
        let v_base = mesh.vertices.len() as u32;
        mesh.vertices.extend([
            Point3::new(0.0, 0.0, -0.02),
            Point3::new(0.01, 0.0, -0.02),
            Point3::new(0.02, 0.0, -0.02), // collinear degenerate
            // Triangle A in z=-0.02 plane
            Point3::new(-0.01, -0.01, -0.02),
            Point3::new(0.01, -0.01, -0.02),
            Point3::new(0.0, 0.01, -0.02),
            // Triangle B crossing Triangle A perpendicularly
            Point3::new(0.0, -0.005, -0.03),
            Point3::new(0.0, 0.005, -0.03),
            Point3::new(0.0, 0.0, -0.01),
            // Triangle C also crossing Triangle A perpendicularly
            Point3::new(0.002, -0.005, -0.03),
            Point3::new(0.002, 0.005, -0.03),
            Point3::new(0.002, 0.0, -0.01),
        ]);
        mesh.triangles.push([v_base, v_base + 1, v_base + 2]);
        mesh.face_tags.push(Some(CardiacSurfaceTag::Scar));
        mesh.triangles.push([v_base + 3, v_base + 4, v_base + 5]);
        mesh.face_tags.push(Some(CardiacSurfaceTag::Scar));
        mesh.triangles.push([v_base + 6, v_base + 7, v_base + 8]);
        mesh.face_tags.push(Some(CardiacSurfaceTag::Scar));
        mesh.triangles.push([v_base + 9, v_base + 10, v_base + 11]);
        mesh.face_tags.push(Some(CardiacSurfaceTag::Scar));

        let report = validate_heart_model(&mesh);
        assert_eq!(report.status, ValidationStatus::NeedsRepair);
        assert!(report.topology.self_intersecting_pairs >= 2);
        assert!(
            report
                .diagnostics
                .iter()
                .any(|d| d.code == DiagnosticCode::PoorTriangleQuality)
        );
        assert!(
            report
                .diagnostics
                .iter()
                .any(|d| d.code == DiagnosticCode::SelfIntersectingTriangles)
        );
    }

    #[test]
    fn exhausted_intersection_budget_never_admits_a_clean_shell() {
        let mesh = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 24, 10, false);
        let result = analyze_with_pair_budget(&mesh, true, 1);
        assert_eq!(result.report.status, ValidationStatus::NeedsRepair);
        assert!(!result.readiness.ready);
        assert_eq!(result.report.topology.self_intersecting_pairs, 0);
        assert!(!result.report.topology.self_intersection_check_complete);
        assert!(!result.readiness.self_intersection_check_complete);
        assert!(result.readiness.diagnostics.iter().any(|d| {
            d.code == DiagnosticCode::SelfIntersectionCheckIncomplete
                && d.severity == DiagnosticSeverity::Error
                && d.message.contains("resource limit")
        }));
    }

    #[test]
    fn large_untagged_preview_defers_intersections_with_repair_diagnostics() {
        let mut mesh = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 128, 65, false);
        assert!(mesh.triangles.len() > UNTAGGED_PREVIEW_FACE_LIMIT);
        mesh.face_tags.fill(None);
        let report = validate_heart_model(&mesh);
        assert_eq!(report.status, ValidationStatus::NeedsRepair);
        assert!(!report.topology.self_intersection_check_complete);
        assert_eq!(report.tags.missing_required.len(), 3);
        assert!(report.diagnostics.iter().any(|d| {
            d.code == DiagnosticCode::SelfIntersectionCheckIncomplete
                && d.message.contains("deferred for large untagged preview")
        }));
    }

    #[test]
    fn readiness_upgrades_moderate_slivers_to_error() {
        // Tall thin LV shell with 96 circumferential segments has moderate sliver angles (~3.7 deg)
        let mesh = make_canonical_lv_shell(0.035, 0.095, 0.025, 0.080, 96, 2, false);
        let report = validate_heart_model(&mesh);
        let readiness = check_meshing_readiness(&mesh);
        assert!(readiness.min_angle_deg < 5.0 && readiness.min_angle_deg >= 1.0);
        assert!(readiness.max_aspect_ratio <= 100.0);
        assert_eq!(report.status, ValidationStatus::Valid);
        assert!(report.diagnostics.iter().any(|d| {
            d.code == DiagnosticCode::PoorTriangleQuality
                && d.severity == DiagnosticSeverity::Warning
        }));
        assert!(!readiness.ready);
        assert!(readiness.diagnostics.iter().any(|d| {
            d.code == DiagnosticCode::PoorTriangleQuality && d.severity == DiagnosticSeverity::Error
        }));
    }

    #[test]
    fn biventricular_shell_validates_lv_and_rv_enclosure() {
        // Construct a clean 1-component biventricular shell in canonical Z-up metres:
        // Base plane at z = 0.02 on a 7x3 grid (x in [-0.042, 0.042], y in [-0.024, 0.024]),
        // with LV hole at cell [1..2, 1..2] and RV hole at cell [5..6, 1..2].
        let nx = 7usize;
        let ny = 3usize;
        let dx = 0.084 / nx as f64;
        let dy = 0.048 / ny as f64;
        let z_base = 0.02;
        let z_epi_bot = -0.05;
        let z_lv_bot = -0.035;
        let z_rv_bot = -0.030;

        let mut vertices = Vec::new();
        let mut triangles = Vec::new();
        let mut face_tags = Vec::new();

        // Top base grid vertices (ix in 0..=7, iy in 0..=3)
        let top_idx = |ix: usize, iy: usize| -> u32 { (iy * (nx + 1) + ix) as u32 };
        for iy in 0..=ny {
            for ix in 0..=nx {
                let x = -0.042 + (ix as f64) * dx;
                let y = -0.024 + (iy as f64) * dy;
                vertices.push(Point3::new(x, y, z_base));
            }
        }

        // Base annulus quads (excluding LV cell (1,1) and RV cell (5,1))
        for iy in 0..ny {
            for ix in 0..nx {
                if iy == 1 && (ix == 1 || ix == 5) {
                    continue;
                }
                let a = top_idx(ix, iy);
                let b = top_idx(ix + 1, iy);
                let c = top_idx(ix + 1, iy + 1);
                let d = top_idx(ix, iy + 1);
                triangles.push([a, b, c]);
                face_tags.push(Some(CardiacSurfaceTag::Base));
                triangles.push([a, c, d]);
                face_tags.push(Some(CardiacSurfaceTag::Base));
            }
        }

        // Outer Epi boundary loop (20 vertices along perimeter) -> tapered down to epi bottom perimeter
        let mut epi_top_loop = Vec::new();
        for ix in 0..nx {
            epi_top_loop.push(top_idx(ix, 0));
        }
        for iy in 0..ny {
            epi_top_loop.push(top_idx(nx, iy));
        }
        for ix in (1..=nx).rev() {
            epi_top_loop.push(top_idx(ix, ny));
        }
        for iy in (1..=ny).rev() {
            epi_top_loop.push(top_idx(0, iy));
        }

        let epi_bot_start = vertices.len() as u32;
        for &top_v in &epi_top_loop {
            let p = vertices[top_v as usize];
            vertices.push(Point3::new(p.x * 0.85, p.y * 0.85, z_epi_bot));
        }
        let epi_bot_center = vertices.len() as u32;
        vertices.push(Point3::new(0.0, 0.0, z_epi_bot - 0.005));

        let m = epi_top_loop.len();
        for i in 0..m {
            let inext = (i + 1) % m;
            let t0 = epi_top_loop[i];
            let t1 = epi_top_loop[inext];
            let b0 = epi_bot_start + i as u32;
            let b1 = epi_bot_start + inext as u32;
            // Outer wall (outward normal pointing away from center)
            triangles.push([t0, b0, b1]);
            face_tags.push(Some(CardiacSurfaceTag::Epi));
            triangles.push([t0, b1, t1]);
            face_tags.push(Some(CardiacSurfaceTag::Epi));
            // Bottom cap (outward normal -Z)
            triangles.push([epi_bot_center, b1, b0]);
            face_tags.push(Some(CardiacSurfaceTag::Epi));
        }

        // Helper to extrude a rectangular cavity downward (outward myocardial normal points INTO cavity)
        let add_cavity_cup =
            |ix: usize,
             iy: usize,
             z_bot: f64,
             tag: CardiacSurfaceTag,
             verts: &mut Vec<Point3<f64>>,
             tris: &mut Vec<[u32; 3]>,
             tags: &mut Vec<Option<CardiacSurfaceTag>>| {
                // Top loop in CCW order around cavity when viewed from +Z:
                // (ix, iy) -> (ix+1, iy) -> (ix+1, iy+1) -> (ix, iy+1)
                let top_ring = [
                    top_idx(ix, iy),
                    top_idx(ix + 1, iy),
                    top_idx(ix + 1, iy + 1),
                    top_idx(ix, iy + 1),
                ];
                let cx = 0.25 * top_ring.iter().map(|&i| verts[i as usize].x).sum::<f64>();
                let cy = 0.25 * top_ring.iter().map(|&i| verts[i as usize].y).sum::<f64>();
                let bot_start = verts.len() as u32;
                for &tv in &top_ring {
                    let p = verts[tv as usize];
                    verts.push(Point3::new(
                        cx + (p.x - cx) * 0.85,
                        cy + (p.y - cy) * 0.85,
                        z_bot,
                    ));
                }
                let bot_center = verts.len() as u32;
                verts.push(Point3::new(cx, cy, z_bot - 0.003));

                for i in 0..4 {
                    let inext = (i + 1) % 4;
                    let t0 = top_ring[i];
                    let t1 = top_ring[inext];
                    let b0 = bot_start + i as u32;
                    let b1 = bot_start + inext as u32;
                    // In base, edge is t1 -> t0 (reversed around hole), so wall uses t0 -> t1 -> b1 -> b0
                    tris.push([t0, t1, b1]);
                    tags.push(Some(tag));
                    tris.push([t0, b1, b0]);
                    tags.push(Some(tag));
                    // Cavity floor (myocardial outward normal +Z into cavity)
                    tris.push([bot_center, b0, b1]);
                    tags.push(Some(tag));
                }
            };

        add_cavity_cup(
            1,
            1,
            z_lv_bot,
            CardiacSurfaceTag::LvEndo,
            &mut vertices,
            &mut triangles,
            &mut face_tags,
        );
        add_cavity_cup(
            5,
            1,
            z_rv_bot,
            CardiacSurfaceTag::RvEndo,
            &mut vertices,
            &mut triangles,
            &mut face_tags,
        );

        let mesh = TaggedTriangleMesh::from_raw_parts(vertices, triangles, face_tags).unwrap();
        let report = validate_heart_model(&mesh);
        assert_eq!(
            report.status,
            ValidationStatus::Valid,
            "{:?}",
            report.diagnostics
        );
        assert!(report.topology.watertight);
        assert!(report.topology.manifold);
        assert!(report.topology.outward_normals);
        assert!(report.anatomy_metrics.lv_endo_enclosed_in_epi);
        assert_eq!(report.anatomy_metrics.rv_endo_enclosed_in_epi, Some(true));
        assert!(report.anatomy_metrics.lv_cavity_volume_ml > 0.0);
        assert!(report.anatomy_metrics.rv_cavity_volume_ml.unwrap() > 0.0);
    }
}
