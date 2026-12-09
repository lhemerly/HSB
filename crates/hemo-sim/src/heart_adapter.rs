//! Library adapters for bounded TetGen cardiac volume meshing and bounded
//! `svMultiPhysics` 3D heart mechanics. Research only; not clinically validated.

use crate::{
    anatomy_boundary, bounded_file, digest, private_dir, private_file, svmp_activation, svmp_solid,
    svmp_solid_active, svmp_solid_transient, write_json,
};
use hemo_core::{MassDensity, Pressure, Time, uom};
use hemo_geom::{
    HalfEdgeMesh,
    heart::{CardiacSurfaceTag, TaggedTriangleMesh},
    volume::{BoundaryFace, TetrahedralMesh},
};
use hemo_io::{
    tetgen,
    vtu::{PointArrayRequest, read_tetrahedral_with_cell_arrays},
};
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{
    collections::{BTreeMap, BTreeSet, HashMap, HashSet},
    env, fmt,
    fmt::Write as _,
    fs,
    io::{BufWriter, Write as _},
    path::{Path, PathBuf},
    process::{Command, Stdio},
    thread,
    time::{Duration, Instant},
};

const MESH_BYTES: u64 = 100_000_000;
const ARTIFACT_BYTES: u64 = 128 * 1024 * 1024;
const TETGEN_WALL_SECONDS: u64 = 120;
const TETGEN_CPU_SECONDS: u64 = 90;

/// Structured error returned by the `hemo-sim` heart adapters.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HeartSimError {
    MesherUnavailable(String),
    SolverUnavailable(String),
    InvalidInput(String),
    ExecutionFailed(String),
}

impl HeartSimError {
    /// Machine-readable error code aligned with `hemo-mcp` contracts.
    pub const fn code(&self) -> &'static str {
        match self {
            Self::MesherUnavailable(_) => "mesher_unavailable",
            Self::SolverUnavailable(_) => "solver_unavailable",
            Self::InvalidInput(_) => "invalid_input",
            Self::ExecutionFailed(_) => "execution_failed",
        }
    }

    /// Human-readable error detail.
    pub fn message(&self) -> &str {
        match self {
            Self::MesherUnavailable(msg)
            | Self::SolverUnavailable(msg)
            | Self::InvalidInput(msg)
            | Self::ExecutionFailed(msg) => msg,
        }
    }
}

impl fmt::Display for HeartSimError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}: {}", self.code(), self.message())
    }
}

impl std::error::Error for HeartSimError {}

fn invalid(msg: impl Into<String>) -> HeartSimError {
    HeartSimError::InvalidInput(msg.into())
}

fn failed(msg: impl Into<String>) -> HeartSimError {
    HeartSimError::ExecutionFailed(msg.into())
}

/// Host runtime configuration for a separately installed TetGen executable.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct TetgenConfig {
    pub binary_path: PathBuf,
}

impl TetgenConfig {
    /// Load TetGen configuration from `HEMO_TETGEN_BIN` in the host environment.
    pub fn from_env() -> Result<Self, HeartSimError> {
        Self::from_lookup(|k| env::var_os(k))
    }

    fn from_lookup(
        lookup: impl Fn(&str) -> Option<std::ffi::OsString>,
    ) -> Result<Self, HeartSimError> {
        let raw = lookup("HEMO_TETGEN_BIN")
            .filter(|v| !v.is_empty())
            .ok_or_else(|| {
                HeartSimError::MesherUnavailable(
                    "HEMO_TETGEN_BIN is not set; install TetGen and configure HEMO_TETGEN_BIN"
                        .into(),
                )
            })?;
        let binary_path = PathBuf::from(raw);
        if !binary_path.is_file() {
            return Err(HeartSimError::MesherUnavailable(format!(
                "HEMO_TETGEN_BIN does not refer to an existing executable file: {}",
                binary_path.display()
            )));
        }
        Ok(Self { binary_path })
    }
}

/// Quality targets passed to TetGen (`-pYq{max_radius_edge_ratio}/{min_dihedral_deg}C`).
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
pub struct TetgenMeshingParams {
    pub max_radius_edge_ratio: f64,
    pub min_dihedral_deg: f64,
}

impl Default for TetgenMeshingParams {
    fn default() -> Self {
        Self {
            max_radius_edge_ratio: 1.4,
            min_dihedral_deg: 5.0,
        }
    }
}

impl TetgenMeshingParams {
    fn validate(&self) -> Result<(), HeartSimError> {
        if !self.max_radius_edge_ratio.is_finite()
            || !(1.0..=10.0).contains(&self.max_radius_edge_ratio)
        {
            return Err(invalid(
                "max_radius_edge_ratio must be finite and within [1.0, 10.0]",
            ));
        }
        if !self.min_dihedral_deg.is_finite() || !(0.1..=45.0).contains(&self.min_dihedral_deg) {
            return Err(invalid(
                "min_dihedral_deg must be finite and within [0.1, 45.0]",
            ));
        }
        Ok(())
    }

    fn flags(&self) -> String {
        format!(
            "-pYq{}/{}C",
            self.max_radius_edge_ratio, self.min_dihedral_deg
        )
    }
}

/// Semantic surface tag mapped onto a single outward boundary triangle of a tetrahedral mesh.
#[derive(Debug, Clone, PartialEq, Eq, Serialize, Deserialize)]
pub struct BoundaryFaceTag {
    pub face_index: usize,
    pub vertices: [u32; 3],
    pub tag: CardiacSurfaceTag,
}

/// Result of bounded TetGen tetrahedral volume meshing with exact boundary tag transfer.
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct MeshHeartVolumeOutput {
    pub mesh_vtu_bytes: Vec<u8>,
    pub boundary_tags: Vec<BoundaryFaceTag>,
    pub node_count: usize,
    pub cell_count: usize,
    pub tetgen_sha256: String,
    pub meshing_receipt: Value,
    pub research_only: bool,
}

fn face_key(mut face: [u32; 3]) -> [u32; 3] {
    face.sort_unstable();
    face
}

fn prepare_work_dir(work_dir: &Path, sentinel: &str) -> Result<PathBuf, HeartSimError> {
    if !work_dir.exists() {
        private_dir(work_dir)
            .map_err(|e| failed(format!("failed to create work directory: {e}")))?;
    } else if !work_dir.is_dir() {
        return Err(invalid("work_dir must be a directory"));
    }
    let canonical = work_dir
        .canonicalize()
        .map_err(|e| failed(format!("failed to canonicalize work directory: {e}")))?;
    if canonical.join(sentinel).exists() {
        return Err(invalid(format!(
            "work directory already contains {sentinel}; provide a fresh directory"
        )));
    }
    Ok(canonical)
}

fn set_private_file_permissions(dir: &Path) -> Result<(), HeartSimError> {
    let entries = fs::read_dir(dir)
        .map_err(|e| failed(format!("failed to scan work directory permissions: {e}")))?;
    for entry in entries {
        let entry = entry.map_err(|e| failed(format!("failed to inspect entry: {e}")))?;
        let file_type = entry
            .file_type()
            .map_err(|e| failed(format!("failed to inspect file type: {e}")))?;
        if file_type.is_file() {
            #[cfg(unix)]
            {
                use std::os::unix::fs::PermissionsExt;
                fs::set_permissions(entry.path(), fs::Permissions::from_mode(0o600))
                    .map_err(|e| failed(format!("failed to set file permissions: {e}")))?;
            }
        }
    }
    Ok(())
}

/// Mesh a validated closed [`TaggedTriangleMesh`] into a tetrahedral volume via bounded TetGen,
/// verify exact surface-to-volume correspondence, and transfer parent [`CardiacSurfaceTag`]s
/// onto every boundary face of the resulting [`TetrahedralMesh`].
pub fn mesh_heart_surface(
    surface: &TaggedTriangleMesh,
    params: TetgenMeshingParams,
    work_dir: &Path,
    config: &TetgenConfig,
) -> Result<MeshHeartVolumeOutput, HeartSimError> {
    params.validate()?;

    if surface.triangles().is_empty() {
        return Err(invalid("surface mesh contains zero triangles"));
    }
    if surface.face_tags().iter().any(Option::is_none) {
        return Err(invalid(
            "all surface triangles must carry a CardiacSurfaceTag before volume meshing",
        ));
    }
    let tri_mesh = surface
        .to_triangle_mesh()
        .map_err(|e| invalid(format!("invalid surface triangle mesh: {e}")))?;
    let half_edge = HalfEdgeMesh::new(tri_mesh)
        .map_err(|e| invalid(format!("surface must be a valid 2-manifold: {e}")))?;
    if !half_edge.is_closed() {
        return Err(invalid("surface mesh must be closed and watertight"));
    }
    let surface_volume = half_edge
        .signed_volume_m3()
        .map_err(|e| invalid(format!("failed to compute surface signed volume: {e}")))?;
    if !surface_volume.is_finite() || surface_volume <= 0.0 {
        return Err(invalid(
            "surface mesh must have positive outward-oriented volume",
        ));
    }

    if config.binary_path.as_os_str().is_empty() || !config.binary_path.is_file() {
        return Err(HeartSimError::MesherUnavailable(format!(
            "TetGen binary does not exist or is not a file: {}",
            config.binary_path.display()
        )));
    }
    let mesher = config.binary_path.canonicalize().map_err(|e| {
        HeartSimError::MesherUnavailable(format!("failed to resolve TetGen binary path: {e}"))
    })?;
    let mesher_bytes = bounded_file(&mesher, 64 * 1024 * 1024).map_err(|e| {
        HeartSimError::MesherUnavailable(format!("failed to read TetGen binary: {e}"))
    })?;
    let tetgen_sha256 = digest(&mesher_bytes);

    if !cfg!(target_os = "linux") {
        return Err(failed("bounded TetGen execution requires Linux"));
    }

    let output = prepare_work_dir(work_dir, "meshing.json")?;
    let flags = params.flags();

    {
        let smesh_file = private_file(&output.join("surface.smesh"))
            .map_err(|e| failed(format!("failed to create surface.smesh: {e}")))?;
        tetgen::write_smesh(&half_edge, BufWriter::new(smesh_file))
            .map_err(|e| invalid(format!("failed to write .smesh surface: {e}")))?;
    }
    let smesh_sha256 = digest(
        &bounded_file(&output.join("surface.smesh"), MESH_BYTES)
            .map_err(|e| failed(format!("failed to hash surface.smesh: {e}")))?,
    );

    let mut receipt = json!({
        "schema": "heart-tetgen-volume-meshing-v1",
        "status": "failed",
        "coordinate_units": "m",
        "surface_model_id": surface.canonical_model_hash(),
        "surface_smesh_sha256": smesh_sha256,
        "tetgen_sha256": tetgen_sha256,
        "arguments": [&flags, "surface.smesh"],
        "quality_targets": {
            "radius_edge_ratio": params.max_radius_edge_ratio,
            "minimum_dihedral_degrees": params.min_dihedral_deg,
        },
        "limits": {
            "native_wall_seconds": TETGEN_WALL_SECONDS,
            "native_cpu_seconds": TETGEN_CPU_SECONDS,
            "native_address_space_bytes": 2_147_483_648u64,
            "native_file_bytes": 100_000_000u64,
        },
        "research_only": true,
        "clinical_validation": false,
    });

    let outcome = (|| -> Result<MeshHeartVolumeOutput, HeartSimError> {
        let log = private_file(&output.join("mesher.log"))
            .map_err(|e| failed(format!("failed to create mesher.log: {e}")))?;
        let errlog = log
            .try_clone()
            .map_err(|e| failed(format!("failed to clone mesher.log handle: {e}")))?;
        let mut child = Command::new("setpriv")
            .args([
                "--pdeathsig",
                "KILL",
                "--",
                "/bin/sh",
                "-c",
                "[ \"$PPID\" = \"$1\" ] || exit 125; shift; exec \"$@\"",
                "heart-mesher-parent-guard",
            ])
            .arg(std::process::id().to_string())
            .arg("prlimit")
            .args([
                &format!("--cpu={TETGEN_CPU_SECONDS}"),
                "--as=2147483648",
                "--fsize=100000000",
                "--nofile=64",
                "--core=0",
                "--",
            ])
            .arg(&mesher)
            .args([flags.as_str(), "surface.smesh"])
            .current_dir(&output)
            .env_clear()
            .env("PATH", "/usr/bin:/bin")
            .env("LC_ALL", "C")
            .env("OMP_NUM_THREADS", "1")
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(errlog))
            .spawn()
            .map_err(|e| failed(format!("failed to spawn bounded TetGen process: {e}")))?;

        let start = Instant::now();
        let status = loop {
            match child.try_wait() {
                Ok(Some(s)) => break s,
                Ok(None) => {}
                Err(error) => {
                    let _ = child.kill();
                    let _ = child.wait();
                    return Err(failed(format!("failed while waiting for TetGen: {error}")));
                }
            }
            if start.elapsed() >= Duration::from_secs(TETGEN_WALL_SECONDS) {
                let _ = child.kill();
                let _ = child.wait();
                return Err(failed("TetGen exceeded wall-time limit"));
            }
            thread::sleep(Duration::from_millis(25));
        };
        receipt["native_elapsed_seconds"] = json!(start.elapsed().as_secs_f64());
        receipt["exit_code"] = json!(status.code());
        if !status.success() {
            return Err(failed(format!(
                "TetGen exited with status {:?}; inspect mesher.log",
                status.code()
            )));
        }

        let nodes_bytes = bounded_file(&output.join("surface.1.node"), MESH_BYTES)
            .map_err(|e| failed(format!("missing or unreadable surface.1.node: {e}")))?;
        let ele_bytes = bounded_file(&output.join("surface.1.ele"), MESH_BYTES)
            .map_err(|e| failed(format!("missing or unreadable surface.1.ele: {e}")))?;
        let nodes_str = std::str::from_utf8(&nodes_bytes)
            .map_err(|e| failed(format!("non-UTF-8 TetGen node output: {e}")))?;
        let ele_str = std::str::from_utf8(&ele_bytes)
            .map_err(|e| failed(format!("non-UTF-8 TetGen element output: {e}")))?;

        let admission = Instant::now();
        let tet_mesh =
            tetgen::read_linear_tetrahedral(nodes_str, ele_str, 1.0, svmp_solid::limits(), || {
                admission.elapsed() >= Duration::from_secs(120)
            })
            .map_err(|e| failed(format!("failed to admit TetGen tetrahedral mesh: {e}")))?;

        let link = anatomy_boundary::link(&half_edge, &tet_mesh).map_err(|e| {
            failed(format!(
                "surface-to-volume boundary correspondence failed: {e}"
            ))
        })?;

        if link.ordered_surface_faces.len() != surface.face_tags().len() {
            return Err(failed(
                "internal surface facet count mismatch during tag transfer",
            ));
        }

        let mut child_tag_map: HashMap<[u32; 3], CardiacSurfaceTag> =
            HashMap::with_capacity(tet_mesh.boundary_faces().len());
        for (parent_idx, children) in link.ordered_surface_faces.iter().enumerate() {
            let tag = surface.face_tags()[parent_idx].ok_or_else(|| {
                failed("missing surface tag during boundary correspondence transfer")
            })?;
            for &child in children {
                if child_tag_map.insert(face_key(child), tag).is_some() {
                    return Err(failed(
                        "duplicate volume boundary face in AnatomyLink::ordered_surface_faces",
                    ));
                }
            }
        }

        let mut boundary_tags = Vec::with_capacity(tet_mesh.boundary_faces().len());
        for (face_index, bf) in tet_mesh.boundary_faces().iter().enumerate() {
            let verts = bf.vertices();
            let tag = *child_tag_map
                .get(&face_key(verts))
                .ok_or_else(|| failed("volume boundary face lacked a parent CardiacSurfaceTag"))?;
            boundary_tags.push(BoundaryFaceTag {
                face_index,
                vertices: verts,
                tag,
            });
        }

        let mut mesh_vtu_bytes = Vec::new();
        tetgen::write_vtu(&tet_mesh, &mut mesh_vtu_bytes)
            .map_err(|e| failed(format!("failed to serialize mesh.vtu: {e}")))?;
        private_file(&output.join("mesh.vtu"))
            .and_then(|mut f| f.write_all(&mesh_vtu_bytes))
            .map_err(|e| failed(format!("failed to write mesh.vtu: {e}")))?;

        let node_count = tet_mesh.vertices_m().len();
        let cell_count = tet_mesh.cells().len();
        receipt["status"] = json!("meshed_unvalidated");
        receipt["result"] = json!({
            "mesh_sha256": digest(&mesh_vtu_bytes),
            "node_sha256": digest(&nodes_bytes),
            "element_sha256": digest(&ele_bytes),
            "node_count": node_count,
            "cell_count": cell_count,
            "boundary_faces": boundary_tags.len(),
            "anatomy_mesh_link": link.receipt,
        });

        Ok(MeshHeartVolumeOutput {
            mesh_vtu_bytes,
            boundary_tags,
            node_count,
            cell_count,
            tetgen_sha256: tetgen_sha256.clone(),
            meshing_receipt: receipt.clone(),
            research_only: true,
        })
    })();

    if let Err(ref err) = outcome {
        receipt["error"] = json!(err.to_string());
    }
    if let Ok(log_bytes) = bounded_file(&output.join("mesher.log"), MESH_BYTES) {
        receipt["mesher_log_sha256"] = json!(digest(&log_bytes));
    }
    set_private_file_permissions(&output)?;
    write_json(&output.join("meshing.json"), &receipt)
        .map_err(|e| failed(format!("failed to write meshing.json: {e}")))?;

    outcome
}

/// Host runtime configuration for a separately installed `svMultiPhysics` executable.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SvMultiPhysicsConfig {
    pub binary_path: PathBuf,
    pub runtime_prefix: PathBuf,
    pub library_dirs: Vec<PathBuf>,
    pub cpu_seconds: u64,
    pub wall_seconds: u64,
}

impl SvMultiPhysicsConfig {
    /// Load `svMultiPhysics` configuration from `HEMO_SVMULTIPHYSICS_BIN`,
    /// `HEMO_SVMP_RUNTIME_PREFIX`, and `HEMO_SVMP_LIBRARY_DIRS`.
    pub fn from_env() -> Result<Self, HeartSimError> {
        Self::from_lookup(|k| env::var_os(k))
    }

    fn from_lookup(
        lookup: impl Fn(&str) -> Option<std::ffi::OsString>,
    ) -> Result<Self, HeartSimError> {
        let bin_raw = lookup("HEMO_SVMULTIPHYSICS_BIN")
            .filter(|v| !v.is_empty())
            .ok_or_else(|| {
                HeartSimError::SolverUnavailable(
                    "HEMO_SVMULTIPHYSICS_BIN is not set; install svMultiPhysics and configure HEMO_SVMULTIPHYSICS_BIN".into(),
                )
            })?;
        let binary_path = PathBuf::from(bin_raw);
        if !binary_path.is_file() {
            return Err(HeartSimError::SolverUnavailable(format!(
                "HEMO_SVMULTIPHYSICS_BIN does not refer to an existing executable file: {}",
                binary_path.display()
            )));
        }

        let runtime_raw = lookup("HEMO_SVMP_RUNTIME_PREFIX")
            .filter(|v| !v.is_empty())
            .ok_or_else(|| {
                HeartSimError::SolverUnavailable(
                    "HEMO_SVMP_RUNTIME_PREFIX is not set; set it to the OpenMPI runtime prefix directory".into(),
                )
            })?;
        let runtime_prefix = PathBuf::from(runtime_raw);
        if !runtime_prefix.is_dir() {
            return Err(HeartSimError::SolverUnavailable(format!(
                "HEMO_SVMP_RUNTIME_PREFIX is not an existing directory: {}",
                runtime_prefix.display()
            )));
        }

        let libs_raw = lookup("HEMO_SVMP_LIBRARY_DIRS")
            .filter(|v| !v.is_empty())
            .ok_or_else(|| {
                HeartSimError::SolverUnavailable(
                    "HEMO_SVMP_LIBRARY_DIRS is not set; provide colon-separated dynamic library directories".into(),
                )
            })?;
        let library_dirs: Vec<PathBuf> = env::split_paths(&libs_raw)
            .filter(|p| !p.as_os_str().is_empty())
            .collect();
        if library_dirs.is_empty() || library_dirs.len() > 8 {
            return Err(HeartSimError::SolverUnavailable(
                "HEMO_SVMP_LIBRARY_DIRS must list between 1 and 8 library directories".into(),
            ));
        }
        for dir in &library_dirs {
            if !dir.is_dir() {
                return Err(HeartSimError::SolverUnavailable(format!(
                    "HEMO_SVMP_LIBRARY_DIRS contains a missing or non-directory path: {}",
                    dir.display()
                )));
            }
        }

        Ok(Self {
            binary_path,
            runtime_prefix,
            library_dirs,
            cpu_seconds: 600,
            wall_seconds: 660,
        })
    }
}

/// Supported solid constitutive models in `svMultiPhysics`.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum HeartConstitutiveModel {
    LinearElastic,
    NeoHookeanSt91,
}

impl From<HeartConstitutiveModel> for svmp_solid::ConstitutiveModel {
    fn from(value: HeartConstitutiveModel) -> Self {
        match value {
            HeartConstitutiveModel::LinearElastic => Self::LinearElastic,
            HeartConstitutiveModel::NeoHookeanSt91 => Self::NeoHookeanSt91,
        }
    }
}

/// Supported boundary conditions on tagged cardiac surface regions (no Robin BC).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum HeartBoundaryCondition {
    ZeroDisplacement { directions: [bool; 3] },
    NormalTraction { outward_pa: f64 },
    FollowerPressure { pressure_pa: f64 },
}

impl HeartBoundaryCondition {
    pub fn normal_traction(outward: Pressure) -> Self {
        Self::NormalTraction {
            outward_pa: outward.get::<uom::si::pressure::pascal>(),
        }
    }

    pub fn follower_pressure(pressure: Pressure) -> Self {
        Self::FollowerPressure {
            pressure_pa: pressure.get::<uom::si::pressure::pascal>(),
        }
    }
}

/// Assignment of a [`HeartBoundaryCondition`] to all volume boundary faces matching a [`CardiacSurfaceTag`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HeartBoundaryGroup {
    pub tag: CardiacSurfaceTag,
    pub condition: HeartBoundaryCondition,
}

/// Explicit transient elastodynamics controls using `uom` SI types at the Rust boundary.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct HeartDynamics {
    pub density: MassDensity,
    pub time_step: Time,
    pub number_of_steps: u32,
    pub output_interval_steps: u32,
    pub pressure_ramp_duration: Time,
    pub nonlinear_relative_tolerance: Option<f64>,
}

/// Prescribed active fiber stress waveform using `uom` SI types at the Rust boundary.
/// Active directions are read from `FIB_DIR` (or `fiber_array_name`) CellData in `mesh_vtu_bytes`.
#[derive(Debug, Clone, PartialEq)]
pub struct HeartActiveFiberStress {
    pub peak_second_piola_stress: Pressure,
    pub ramp_duration: Option<Time>,
    pub cycle_period: Option<Time>,
    pub fiber_array_name: Option<String>,
}

/// Typed SI request for running bounded `svMultiPhysics` cardiac solid mechanics.
#[derive(Debug, Clone)]
pub struct HeartMechanicsRequest {
    pub mesh_vtu_bytes: Vec<u8>,
    pub boundary_tags: Vec<BoundaryFaceTag>,
    pub young_modulus: Pressure,
    pub poisson_ratio: f64,
    pub constitutive_model: Option<HeartConstitutiveModel>,
    pub dynamics: Option<HeartDynamics>,
    pub lv_pressure: Option<Pressure>,
    pub rv_pressure: Option<Pressure>,
    pub active_fiber_stress: Option<HeartActiveFiberStress>,
    pub boundaries: Option<Vec<HeartBoundaryGroup>>,
}

/// Validated metadata for one saved `svMultiPhysics` output frame (`native/1-procs/result_NNN.vtu`).
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HeartMechanicsFrame {
    pub step: u32,
    pub time_seconds: Option<f64>,
    pub vtu_rel_path: String,
    pub sha256: String,
    pub bytes: usize,
    pub maximum_displacement_m: f64,
    pub details: Value,
}

/// Structured output returned by [`run_heart_mechanics`].
#[derive(Debug, Clone, PartialEq, Serialize, Deserialize)]
pub struct HeartMechanicsOutput {
    pub constitutive_model: HeartConstitutiveModel,
    pub frames: Vec<HeartMechanicsFrame>,
    pub maximum_displacement_m: f64,
    pub execution_json: Value,
    pub research_only: bool,
}

struct PreparedMechanics {
    model: HeartConstitutiveModel,
    young_modulus_pa: f64,
    poisson_ratio: f64,
    mesh: TetrahedralMesh,
    case_bytes: Vec<u8>,
    dynamics: Option<svmp_solid_transient::Dynamics>,
    active: Option<svmp_solid_active::ActiveFiberStress>,
    fiber_field: Option<svmp_solid_active::FiberField>,
    groups: Vec<Vec<BoundaryFace>>,
    resolved_boundaries: Vec<HeartBoundaryGroup>,
}

impl fmt::Debug for PreparedMechanics {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("PreparedMechanics")
            .field("model", &self.model)
            .field("cells", &self.mesh.cells().len())
            .finish()
    }
}

fn prepare_mechanics(request: &HeartMechanicsRequest) -> Result<PreparedMechanics, HeartSimError> {
    if request.mesh_vtu_bytes.is_empty() || request.mesh_vtu_bytes.len() as u64 > MESH_BYTES {
        return Err(invalid(
            "mesh_vtu_bytes must be non-empty and within the 100 MB input limit",
        ));
    }

    let model = request.constitutive_model.unwrap_or_else(|| {
        if request.lv_pressure.is_some()
            || request.rv_pressure.is_some()
            || request.dynamics.is_some()
            || request.active_fiber_stress.is_some()
        {
            HeartConstitutiveModel::NeoHookeanSt91
        } else {
            HeartConstitutiveModel::LinearElastic
        }
    });

    let young_modulus_pa = request.young_modulus.get::<uom::si::pressure::pascal>();
    if !young_modulus_pa.is_finite() || !(1.0..=1e12).contains(&young_modulus_pa) {
        return Err(invalid(
            "young_modulus must be finite and within [1.0, 1e12] Pa",
        ));
    }
    if !request.poisson_ratio.is_finite() || !(-0.9..=0.49).contains(&request.poisson_ratio) {
        return Err(invalid(
            "poisson_ratio must be finite and within [-0.9, 0.49]",
        ));
    }

    let dynamics = match &request.dynamics {
        Some(d) => {
            if model != HeartConstitutiveModel::NeoHookeanSt91 {
                return Err(invalid(
                    "transient dynamics requires neo_hookean_st91 constitutive_model",
                ));
            }
            let dyn_internal = svmp_solid_transient::Dynamics {
                density_kg_m3: d
                    .density
                    .get::<uom::si::mass_density::kilogram_per_cubic_meter>(),
                time_step_seconds: d.time_step.get::<uom::si::time::second>(),
                number_of_steps: d.number_of_steps,
                output_interval_steps: d.output_interval_steps,
                pressure_ramp_seconds: d.pressure_ramp_duration.get::<uom::si::time::second>(),
                nonlinear_relative_tolerance: d.nonlinear_relative_tolerance.unwrap_or(1e-10),
            };
            dyn_internal
                .validate()
                .map_err(|e| invalid(format!("invalid dynamics parameters: {e}")))?;
            Some(dyn_internal)
        }
        None => None,
    };

    let active = match &request.active_fiber_stress {
        Some(a) => {
            let dyn_ref = dynamics.as_ref().ok_or_else(|| {
                invalid("active_fiber_stress requires dynamics and neo_hookean_st91")
            })?;
            if model != HeartConstitutiveModel::NeoHookeanSt91 {
                return Err(invalid(
                    "active_fiber_stress requires neo_hookean_st91 constitutive_model",
                ));
            }
            let array = a
                .fiber_array_name
                .clone()
                .unwrap_or_else(|| "FIB_DIR".to_string());
            let active_internal = svmp_solid_active::ActiveFiberStress {
                peak_second_piola_stress_pa: a
                    .peak_second_piola_stress
                    .get::<uom::si::pressure::pascal>(),
                ramp_seconds: a.ramp_duration.map(|t| t.get::<uom::si::time::second>()),
                cycle_period_seconds: a.cycle_period.map(|t| t.get::<uom::si::time::second>()),
                fibers: svmp_solid_active::Fibers::MeshCellDataLps { array },
            };
            active_internal
                .validate(dyn_ref)
                .map_err(|e| invalid(format!("invalid active_fiber_stress parameters: {e}")))?;
            Some(active_internal)
        }
        None => None,
    };

    let decoded = svmp_solid::decode_mesh(&request.mesh_vtu_bytes, &[])
        .map_err(|e| invalid(format!("failed to decode mesh VTU: {e}")))?;
    let imported = decoded
        .into_si(1.0, svmp_solid::limits(), || false)
        .map_err(|e| invalid(format!("invalid tetrahedral volume mesh: {e}")))?;
    let mesh = imported.mesh;

    if request.boundary_tags.len() != mesh.boundary_faces().len() {
        return Err(invalid(format!(
            "boundary_tags length ({}) must match volume mesh boundary face count ({})",
            request.boundary_tags.len(),
            mesh.boundary_faces().len()
        )));
    }

    let mut seen_face_indices = HashSet::with_capacity(mesh.boundary_faces().len());
    let mut tag_faces: BTreeMap<CardiacSurfaceTag, Vec<BoundaryFace>> = BTreeMap::new();
    for bt in &request.boundary_tags {
        if bt.face_index >= mesh.boundary_faces().len() || !seen_face_indices.insert(bt.face_index)
        {
            return Err(invalid(
                "boundary_tags contains out-of-range or duplicate face_index",
            ));
        }
        let bf = mesh.boundary_faces()[bt.face_index];
        if face_key(bt.vertices) != face_key(bf.vertices()) {
            return Err(invalid(format!(
                "boundary_tags[{idx}] vertices do not match volume boundary face {idx}",
                idx = bt.face_index
            )));
        }
        tag_faces.entry(bt.tag).or_default().push(bf);
    }

    let fiber_field = match &active {
        Some(a) => {
            // Confirm array exists in mesh_vtu_bytes with expected CellData count & unit norms.
            if let svmp_solid_active::Fibers::MeshCellDataLps { array } = &a.fibers {
                read_tetrahedral_with_cell_arrays(
                    &request.mesh_vtu_bytes,
                    &[],
                    &[PointArrayRequest {
                        name: array,
                        components: 3,
                    }],
                    svmp_solid::vtu_limits(),
                    || false,
                )
                .map_err(|e| {
                    invalid(format!(
                        "active_fiber_stress requires '{array}' cell array in mesh VTU: {e}"
                    ))
                })?;
            }
            Some(
                a.field(&request.mesh_vtu_bytes, mesh.cells().len())
                    .map_err(|e| invalid(format!("invalid mesh fiber field: {e}")))?,
            )
        }
        None => None,
    };

    let resolved_boundaries: Vec<HeartBoundaryGroup> = match &request.boundaries {
        Some(explicit) => {
            if request.lv_pressure.is_some() || request.rv_pressure.is_some() {
                return Err(invalid(
                    "specify either explicit boundaries or lv_pressure/rv_pressure defaults, not both",
                ));
            }
            if explicit.is_empty() || explicit.len() > 64 {
                return Err(invalid("boundaries must contain between 1 and 64 groups"));
            }
            let mut seen_tags = BTreeSet::new();
            for group in explicit {
                if !seen_tags.insert(group.tag) {
                    return Err(invalid(format!(
                        "duplicate boundary condition for tag '{}'",
                        group.tag
                    )));
                }
            }
            explicit.clone()
        }
        None => {
            if !tag_faces.contains_key(&CardiacSurfaceTag::Base) {
                return Err(invalid(
                    "default boundary mapping requires 'base' surface faces in boundary_tags",
                ));
            }
            let mut defaults = vec![HeartBoundaryGroup {
                tag: CardiacSurfaceTag::Base,
                condition: HeartBoundaryCondition::ZeroDisplacement {
                    directions: [true, true, true],
                },
            }];
            if let Some(lv_p) = request.lv_pressure {
                if !tag_faces.contains_key(&CardiacSurfaceTag::LvEndo) {
                    return Err(invalid(
                        "lv_pressure specified but no 'lv_endo' faces exist in boundary_tags",
                    ));
                }
                defaults.push(HeartBoundaryGroup {
                    tag: CardiacSurfaceTag::LvEndo,
                    condition: HeartBoundaryCondition::follower_pressure(lv_p),
                });
            }
            if let Some(rv_p) = request.rv_pressure {
                if !tag_faces.contains_key(&CardiacSurfaceTag::RvEndo) {
                    return Err(invalid(
                        "rv_pressure specified but no 'rv_endo' faces exist in boundary_tags",
                    ));
                }
                defaults.push(HeartBoundaryGroup {
                    tag: CardiacSurfaceTag::RvEndo,
                    condition: HeartBoundaryCondition::follower_pressure(rv_p),
                });
            }
            defaults
        }
    };

    let mut groups = Vec::with_capacity(resolved_boundaries.len());
    let mut boundaries_json = Vec::with_capacity(resolved_boundaries.len());
    for group in &resolved_boundaries {
        let faces = tag_faces.get(&group.tag).ok_or_else(|| {
            invalid(format!(
                "boundary condition references tag '{}' which has no faces in boundary_tags",
                group.tag
            ))
        })?;
        let face_verts: Vec<[u32; 3]> = faces.iter().map(BoundaryFace::vertices).collect();
        let entry = match group.condition {
            HeartBoundaryCondition::ZeroDisplacement { directions } => json!({
                "type": "zero_displacement",
                "directions": directions,
                "faces": face_verts,
            }),
            HeartBoundaryCondition::NormalTraction { outward_pa } => json!({
                "type": "normal_traction",
                "outward_pa": outward_pa,
                "faces": face_verts,
            }),
            HeartBoundaryCondition::FollowerPressure { pressure_pa } => json!({
                "type": "follower_pressure",
                "pressure_pa": pressure_pa,
                "faces": face_verts,
            }),
        };
        boundaries_json.push(entry);
        groups.push(faces.clone());
    }

    let internal_model: svmp_solid::ConstitutiveModel = model.into();
    let schema = if active.is_some() {
        svmp_solid_active::SCHEMA
    } else if dynamics.is_some() {
        svmp_solid_transient::SCHEMA
    } else {
        internal_model.schema()
    };

    let mut case_json = json!({
        "schema": schema,
        "mesh": "mesh.vtu",
        "coordinate_units": "m",
        "young_modulus_pa": young_modulus_pa,
        "poisson_ratio": request.poisson_ratio,
        "boundaries": boundaries_json,
    });
    if let Some(d) = &dynamics {
        case_json["dynamics"] = json!(d);
    }
    if let Some(a) = &active {
        case_json["active_fiber_stress"] = json!(a);
    }
    let case_bytes = serde_json::to_vec_pretty(&case_json)
        .map_err(|e| failed(format!("failed to serialize case JSON: {e}")))?;

    svmp_solid::admit_case_bytes(&case_bytes, &mesh)
        .map_err(|e| invalid(format!("case rejected by solid admission: {e}")))?;

    Ok(PreparedMechanics {
        model,
        young_modulus_pa,
        poisson_ratio: request.poisson_ratio,
        mesh,
        case_bytes,
        dynamics,
        active,
        fiber_field,
        groups,
        resolved_boundaries,
    })
}

fn mesh_xml(mesh: &TetrahedralMesh) -> String {
    let mut xml = format!(
        "<?xml version=\"1.0\"?><VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\"><Points>",
        mesh.vertices_m().len(),
        mesh.cells().len()
    );
    svmp_solid::array(
        &mut xml,
        "Float64",
        "Points",
        3,
        mesh.vertices_m()
            .iter()
            .flat_map(|p| [p.x.to_string(), p.y.to_string(), p.z.to_string()]),
    );
    xml.push_str("</Points><Cells>");
    svmp_solid::array(
        &mut xml,
        "Int32",
        "connectivity",
        1,
        mesh.cells().iter().flatten().map(u32::to_string),
    );
    svmp_solid::array(
        &mut xml,
        "Int32",
        "offsets",
        1,
        (1..=mesh.cells().len()).map(|i| (i * 4).to_string()),
    );
    svmp_solid::array(
        &mut xml,
        "UInt8",
        "types",
        1,
        mesh.cells().iter().map(|_| "10".into()),
    );
    xml.push_str("</Cells><PointData>");
    svmp_solid::array(
        &mut xml,
        "Int32",
        "GlobalNodeID",
        1,
        (1..=mesh.vertices_m().len()).map(|i| i.to_string()),
    );
    xml.push_str("</PointData><CellData>");
    svmp_solid::array(
        &mut xml,
        "Int32",
        "GlobalElementID",
        1,
        (1..=mesh.cells().len()).map(|i| i.to_string()),
    );
    xml.push_str("</CellData></Piece></UnstructuredGrid></VTKFile>\n");
    xml
}

fn solver_xml(prep: &PreparedMechanics) -> String {
    let mut xml = String::from(
        "<?xml version=\"1.0\"?><svMultiPhysicsFile version=\"0.1\"><GeneralSimulationParameters><Continue_previous_simulation>0</Continue_previous_simulation><Number_of_spatial_dimensions>3</Number_of_spatial_dimensions><Number_of_time_steps>2</Number_of_time_steps><Time_step_size>1</Time_step_size><Spectral_radius_of_infinite_time_step>0</Spectral_radius_of_infinite_time_step><Save_results_to_VTK_format>true</Save_results_to_VTK_format><Name_prefix_of_saved_VTK_files>result</Name_prefix_of_saved_VTK_files><Increment_in_saving_VTK_files>1</Increment_in_saving_VTK_files><Start_saving_after_time_step>1</Start_saving_after_time_step><Increment_in_saving_restart_files>2</Increment_in_saving_restart_files><Verbose>1</Verbose><Warning>1</Warning><Debug>0</Debug></GeneralSimulationParameters><Add_mesh name=\"solid\"><Mesh_file_path>mesh.vtu</Mesh_file_path>",
    );
    for i in 0..prep.resolved_boundaries.len() {
        write!(
            xml,
            "<Add_face name=\"b{i}\"><Face_file_path>face-{i}.vtp</Face_file_path></Add_face>"
        )
        .unwrap();
    }
    if prep.model == HeartConstitutiveModel::NeoHookeanSt91 {
        write!(
            xml,
            "</Add_mesh><Add_equation type=\"struct\"><Coupled>true</Coupled><Min_iterations>3</Min_iterations><Max_iterations>32</Max_iterations><Tolerance>1e-10</Tolerance><Density>0</Density><Elasticity_modulus>{}</Elasticity_modulus><Poisson_ratio>{}</Poisson_ratio><Constitutive_model type=\"neoHookean\"></Constitutive_model><Dilational_penalty_model>ST91</Dilational_penalty_model><LS type=\"GMRES\"><Linear_algebra type=\"fsils\"><Preconditioner>fsils</Preconditioner></Linear_algebra><Tolerance>1e-12</Tolerance><Absolute_tolerance>1e-18</Absolute_tolerance><Max_iterations>2000</Max_iterations></LS><Output type=\"Spatial\"><Displacement>true</Displacement><VonMises_stress>true</VonMises_stress><Jacobian>true</Jacobian><Cauchy_stress>true</Cauchy_stress></Output>",
            prep.young_modulus_pa, prep.poisson_ratio
        )
        .unwrap();
    } else {
        write!(
            xml,
            "</Add_mesh><Add_equation type=\"linear_elasticity\"><Coupled>true</Coupled><Min_iterations>1</Min_iterations><Max_iterations>12</Max_iterations><Tolerance>1e-10</Tolerance><Density>0</Density><Elasticity_modulus>{}</Elasticity_modulus><Poisson_ratio>{}</Poisson_ratio><LS type=\"CG\"><Linear_algebra type=\"fsils\"><Preconditioner>fsils</Preconditioner></Linear_algebra><Tolerance>1e-12</Tolerance><Absolute_tolerance>1e-18</Absolute_tolerance><Max_iterations>2000</Max_iterations></LS><Output type=\"Spatial\"><Displacement>true</Displacement><VonMises_stress>true</VonMises_stress></Output>",
            prep.young_modulus_pa, prep.poisson_ratio
        )
        .unwrap();
    }
    for (i, group) in prep.resolved_boundaries.iter().enumerate() {
        write!(xml, "<Add_BC name=\"b{i}\">").unwrap();
        match group.condition {
            HeartBoundaryCondition::ZeroDisplacement { directions: d } => {
                write!(
                    xml,
                    "<Type>Dir</Type><Value>0</Value><Effective_direction>({}, {}, {})</Effective_direction><Impose_on_state_variable_integral>true</Impose_on_state_variable_integral><Zero_out_perimeter>false</Zero_out_perimeter></Add_BC>",
                    u8::from(d[0]),
                    u8::from(d[1]),
                    u8::from(d[2])
                )
                .unwrap();
            }
            HeartBoundaryCondition::NormalTraction { outward_pa } => {
                write!(
                    xml,
                    "<Type>Neu</Type><Value>{}</Value></Add_BC>",
                    -outward_pa
                )
                .unwrap();
            }
            HeartBoundaryCondition::FollowerPressure { pressure_pa } => {
                if prep.dynamics.is_some() {
                    write!(
                        xml,
                        "<Type>Neu</Type><Time_dependence>Unsteady</Time_dependence><Temporal_values_file_path>pressure-{i}.dat</Temporal_values_file_path><Ramp_function>true</Ramp_function><Follower_pressure_load>true</Follower_pressure_load></Add_BC>"
                    )
                    .unwrap();
                } else {
                    write!(
                        xml,
                        "<Type>Neu</Type><Value>{pressure_pa}</Value><Follower_pressure_load>true</Follower_pressure_load></Add_BC>"
                    )
                    .unwrap();
                }
            }
        }
    }
    xml.push_str("</Add_equation></svMultiPhysicsFile>\n");
    let xml = if let Some(d) = &prep.dynamics {
        d.configure_xml(xml)
    } else {
        xml
    };
    if let Some(a) = &prep.active {
        a.configure_xml(xml)
    } else {
        xml
    }
}

fn save_execution_atomic(output: &Path, receipt: &Value) -> Result<(), HeartSimError> {
    write_json(&output.join("execution.next.json"), receipt)
        .map_err(|e| failed(format!("failed to write execution.next.json: {e}")))?;
    fs::rename(
        output.join("execution.next.json"),
        output.join("execution.json"),
    )
    .map_err(|e| failed(format!("failed to finalize execution.json: {e}")))?;
    Ok(())
}

/// Run bounded `svMultiPhysics` 3D solid mechanics on a tagged heart volume mesh.
pub fn run_heart_mechanics(
    request: &HeartMechanicsRequest,
    work_dir: &Path,
    config: &SvMultiPhysicsConfig,
) -> Result<HeartMechanicsOutput, HeartSimError> {
    let prep = prepare_mechanics(request)?;

    if config.cpu_seconds == 0 || config.wall_seconds < config.cpu_seconds {
        return Err(invalid(
            "SvMultiPhysicsConfig requires positive cpu_seconds and wall_seconds >= cpu_seconds",
        ));
    }

    if config.binary_path.as_os_str().is_empty() || !config.binary_path.is_file() {
        return Err(HeartSimError::SolverUnavailable(format!(
            "svMultiPhysics binary does not exist or is not a file: {}",
            config.binary_path.display()
        )));
    }
    let solver = config.binary_path.canonicalize().map_err(|e| {
        HeartSimError::SolverUnavailable(format!("failed to resolve svMultiPhysics path: {e}"))
    })?;
    let solver_hash = digest(&bounded_file(&solver, ARTIFACT_BYTES).map_err(|e| {
        HeartSimError::SolverUnavailable(format!("failed to read svMultiPhysics binary: {e}"))
    })?);

    if config.runtime_prefix.as_os_str().is_empty() || !config.runtime_prefix.is_dir() {
        return Err(HeartSimError::SolverUnavailable(format!(
            "svMultiPhysics runtime_prefix is not an existing directory: {}",
            config.runtime_prefix.display()
        )));
    }
    let runtime = config.runtime_prefix.canonicalize().map_err(|e| {
        HeartSimError::SolverUnavailable(format!("failed to resolve runtime_prefix: {e}"))
    })?;

    if config.library_dirs.is_empty() || config.library_dirs.len() > 8 {
        return Err(HeartSimError::SolverUnavailable(
            "SvMultiPhysicsConfig requires between 1 and 8 library_dirs".into(),
        ));
    }
    let mut libraries = Vec::with_capacity(config.library_dirs.len());
    for dir in &config.library_dirs {
        if !dir.is_dir() {
            return Err(HeartSimError::SolverUnavailable(format!(
                "svMultiPhysics library directory does not exist: {}",
                dir.display()
            )));
        }
        let canon = dir.canonicalize().map_err(|e| {
            HeartSimError::SolverUnavailable(format!("failed to resolve library_dir: {e}"))
        })?;
        if libraries.contains(&canon) {
            return Err(HeartSimError::SolverUnavailable(format!(
                "duplicate library directory: {}",
                canon.display()
            )));
        }
        libraries.push(canon);
    }
    let library_path = env::join_paths(&libraries)
        .map_err(|e| HeartSimError::SolverUnavailable(format!("invalid library dirs: {e}")))?;

    if !cfg!(target_os = "linux") {
        return Err(failed("bounded svMultiPhysics execution requires Linux"));
    }

    let output = prepare_work_dir(work_dir, "execution.json")?;
    private_file(&output.join("case.json"))
        .and_then(|mut f| f.write_all(&prep.case_bytes))
        .map_err(|e| failed(format!("failed to write case.json: {e}")))?;
    private_file(&output.join("mesh.vtu"))
        .and_then(|mut f| f.write_all(&request.mesh_vtu_bytes))
        .map_err(|e| failed(format!("failed to write mesh.vtu: {e}")))?;

    let work = output.join("native");
    private_dir(&work).map_err(|e| failed(format!("failed to create native work dir: {e}")))?;

    let native_mesh_xml = if let Some(field) = &prep.fiber_field {
        field.attach_to_native_mesh(mesh_xml(&prep.mesh))
    } else {
        mesh_xml(&prep.mesh)
    };
    let mut inputs = vec![
        ("mesh.vtu".to_string(), native_mesh_xml),
        ("solver.xml".to_string(), solver_xml(&prep)),
    ];
    for (i, faces) in prep.groups.iter().enumerate() {
        inputs.push((
            format!("face-{i}.vtp"),
            svmp_solid::face_xml(&prep.mesh, faces),
        ));
    }
    if let Some(d) = &prep.dynamics {
        for (i, group) in prep.resolved_boundaries.iter().enumerate() {
            if let HeartBoundaryCondition::FollowerPressure { pressure_pa } = group.condition {
                inputs.push((format!("pressure-{i}.dat"), d.pressure_series(pressure_pa)));
            }
        }
    }
    if let Some(a) = &prep.active {
        let dyn_ref = prep
            .dynamics
            .as_ref()
            .ok_or_else(|| failed("internal error: active dynamics missing"))?;
        inputs.push((
            "active-fiber-stress.dat".to_string(),
            a.temporal_series(dyn_ref),
        ));
    }
    for (name, content) in &inputs {
        private_file(&work.join(name))
            .and_then(|mut f| f.write_all(content.as_bytes()))
            .map_err(|e| failed(format!("failed to write native/{name}: {e}")))?;
    }

    let internal_model: svmp_solid::ConstitutiveModel = prep.model.into();
    let physics = if prep.active.is_some() {
        svmp_solid_active::PHYSICS
    } else if prep.dynamics.is_some() {
        svmp_solid_transient::PHYSICS
    } else {
        internal_model.physics()
    };

    let mut receipt = json!({
        "schema": "heart-native-solid-run-v1",
        "status": "running",
        "physics": physics,
        "constitutive_model": prep.model,
        "coordinate_units": "m",
        "stress_units": "Pa",
        "displacement_units": "m",
        "solver_sha256": solver_hash,
        "case_sha256": digest(&prep.case_bytes),
        "source_mesh_sha256": digest(&request.mesh_vtu_bytes),
        "vertices": prep.mesh.vertices_m().len(),
        "tetrahedra": prep.mesh.cells().len(),
        "boundary_faces": prep.mesh.boundary_faces().len(),
        "young_modulus_pa": prep.young_modulus_pa,
        "poisson_ratio": prep.poisson_ratio,
        "runtime_prefix_asserted": runtime,
        "library_directories_asserted": libraries,
        "inputs": inputs.iter().map(|(name, body)| json!({
            "file": format!("native/{name}"),
            "sha256": digest(body.as_bytes()),
        })).collect::<Vec<_>>(),
        "limits": {
            "wall_seconds": config.wall_seconds,
            "cpu_seconds": config.cpu_seconds,
            "address_space_bytes": 8_589_934_592u64,
            "file_bytes": ARTIFACT_BYTES,
        },
        "research_only": true,
        "clinical_validation": false,
    });
    if let Some(d) = &prep.dynamics {
        receipt["dynamics"] = json!(d);
        receipt["time_units"] = json!("s");
    }
    if let Some(a) = &prep.active {
        receipt["active_fiber_stress"] = json!(a);
    }
    if let Some(f) = &prep.fiber_field {
        receipt["fiber_binding"] = f.binding.clone();
    }
    save_execution_atomic(&output, &receipt)?;

    let outcome = (|| -> Result<HeartMechanicsOutput, HeartSimError> {
        let log = private_file(&output.join("solver.log"))
            .map_err(|e| failed(format!("failed to create solver.log: {e}")))?;
        let err = log
            .try_clone()
            .map_err(|e| failed(format!("failed to clone solver.log handle: {e}")))?;

        let mut command = Command::new("setpriv");
        command
            .args([
                "--pdeathsig",
                "KILL",
                "--",
                "/bin/sh",
                "-c",
                "[ \"$PPID\" = \"$1\" ] || exit 125; shift; exec \"$@\"",
                "heart-native-parent-guard",
            ])
            .arg(std::process::id().to_string())
            .arg("prlimit")
            .arg(format!("--cpu={}", config.cpu_seconds))
            .args([
                "--as=8589934592",
                "--fsize=134217728",
                "--nofile=256",
                "--core=0",
                "--",
            ])
            .arg(&solver)
            .arg("solver.xml")
            .current_dir(&work)
            .env_clear()
            .env("PATH", "/usr/bin:/bin")
            .env("LC_ALL", "C")
            .env("OMP_NUM_THREADS", "1")
            .env("OPENBLAS_NUM_THREADS", "1")
            .env("OPAL_PREFIX", &runtime)
            .env("PMIX_PREFIX", &runtime)
            .env("PRTE_PREFIX", &runtime)
            .env("LD_LIBRARY_PATH", &library_path)
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(err));
        if let Some(home) = env::var_os("HOME") {
            command.env("HOME", home);
        }

        let mut child = command
            .spawn()
            .map_err(|e| failed(format!("failed to spawn bounded svMultiPhysics: {e}")))?;
        let start = Instant::now();
        let status = loop {
            match child.try_wait() {
                Ok(Some(s)) => break s,
                Ok(None) => {}
                Err(error) => {
                    let _ = child.kill();
                    let _ = child.wait();
                    return Err(failed(format!(
                        "failed while waiting for svMultiPhysics: {error}"
                    )));
                }
            }
            if start.elapsed() >= Duration::from_secs(config.wall_seconds) {
                let _ = child.kill();
                let _ = child.wait();
                return Err(failed("svMultiPhysics exceeded wall-time limit"));
            }
            thread::sleep(Duration::from_millis(50));
        };

        receipt["elapsed_seconds"] = json!(start.elapsed().as_secs_f64());
        receipt["exit_code"] = json!(status.code());
        #[cfg(unix)]
        {
            use std::os::unix::process::ExitStatusExt;
            receipt["termination_signal"] = json!(status.signal());
        }

        let log_bytes = bounded_file(&output.join("solver.log"), ARTIFACT_BYTES)
            .map_err(|e| failed(format!("failed to read solver.log: {e}")))?;
        receipt["solver_log_sha256"] = json!(digest(&log_bytes));
        if !status.success() {
            return Err(failed(format!(
                "svMultiPhysics failed with exit status {:?}; inspect solver.log",
                status.code()
            )));
        }

        let log_text = String::from_utf8_lossy(&log_bytes);
        if log_text.lines().any(|line| line.contains("WARNING")) {
            return Err(failed(
                "svMultiPhysics reported a WARNING in solver.log; execution rejected",
            ));
        }

        for (name, body) in &inputs {
            let current = bounded_file(&work.join(name), MESH_BYTES)
                .map_err(|e| failed(format!("failed to re-read native/{name}: {e}")))?;
            if current != body.as_bytes() {
                return Err(failed(format!("native solver modified input file {name}")));
            }
        }

        if let Some(d) = &prep.dynamics {
            let clean = log_text
                .lines()
                .filter(|line| !line.contains("WARNING"))
                .collect::<Vec<_>>()
                .join("\n");
            let stopping = svmp_activation::structural_status_with_output(
                &clean,
                d.number_of_steps as usize,
                32,
                d.nonlinear_relative_tolerance,
                d.output_interval_steps as usize,
            )
            .map_err(|e| failed(format!("invalid transient solver log: {e}")))?;
            let converged = stopping["status"] == "converged";
            receipt["nonlinear_stopping"] = stopping;
            if !converged {
                return Err(failed(
                    "one or more transient steps failed nonlinear stopping checks",
                ));
            }
        }

        let saved_steps = prep
            .dynamics
            .as_ref()
            .map_or_else(|| vec![1, 2], svmp_solid_transient::Dynamics::saved_steps);
        let expected_cells = svmp_solid::native_cell_order(&prep.mesh);
        let mut frames = Vec::with_capacity(saved_steps.len());
        let mut maximum_displacement_m = 0.0_f64;

        for step in saved_steps {
            let rel_path = format!("native/1-procs/result_{step:03}.vtu");
            let bytes = bounded_file(&output.join(&rel_path), MESH_BYTES)
                .map_err(|e| failed(format!("missing or unreadable {rel_path}: {e}")))?;
            let mut fields = vec![PointArrayRequest {
                name: "Displacement",
                components: 3,
            }];
            if prep.dynamics.is_some() {
                fields.extend([
                    PointArrayRequest {
                        name: "Velocity",
                        components: 3,
                    },
                    PointArrayRequest {
                        name: "Acceleration",
                        components: 3,
                    },
                ]);
            }
            let decoded = svmp_solid::decode_mesh(&bytes, &fields)
                .map_err(|e| failed(format!("failed to decode {rel_path}: {e}")))?;
            let positions = decoded.positions_source_units();
            if positions.len() != prep.mesh.vertices_m().len()
                || decoded.cells() != expected_cells
                || positions.iter().zip(prep.mesh.vertices_m()).any(|(p, q)| {
                    *p != [q.x, q.y, q.z]
                        && *p
                            != [
                                f64::from(q.x as f32),
                                f64::from(q.y as f32),
                                f64::from(q.z as f32),
                            ]
                })
            {
                return Err(failed(format!(
                    "{rel_path} altered mesh coordinates or connectivity"
                )));
            }
            let disp = decoded.point_arrays()[0].values();
            let frame_max_disp = disp
                .chunks_exact(3)
                .map(|v| v[0].hypot(v[1]).hypot(v[2]))
                .fold(0.0_f64, f64::max);
            if !frame_max_disp.is_finite() {
                return Err(failed(format!(
                    "{rel_path} contains non-finite displacements"
                )));
            }
            maximum_displacement_m = maximum_displacement_m.max(frame_max_disp);

            let mut details = if let Some(d) = &prep.dynamics {
                d.frame(
                    &prep.mesh,
                    [
                        disp,
                        decoded.point_arrays()[1].values(),
                        decoded.point_arrays()[2].values(),
                    ],
                    step,
                    decoded.time_value_source_units(),
                )
                .map_err(|e| {
                    failed(format!(
                        "transient frame validation failed on {rel_path}: {e}"
                    ))
                })?
            } else {
                json!({
                    "step": step,
                    "maximum_displacement_m": frame_max_disp,
                })
            };
            if let Some(a) = &prep.active {
                let t = details["time_seconds"]
                    .as_f64()
                    .ok_or_else(|| failed("active frame missing time_seconds"))?;
                details["prescribed_fiber_second_piola_coefficient_pa"] = json!(a.coefficient(t));
            }
            let frame_sha = digest(&bytes);
            details["file"] = json!(&rel_path);
            details["sha256"] = json!(&frame_sha);
            details["bytes"] = json!(bytes.len());

            frames.push(HeartMechanicsFrame {
                step,
                time_seconds: details.get("time_seconds").and_then(Value::as_f64),
                vtu_rel_path: rel_path,
                sha256: frame_sha,
                bytes: bytes.len(),
                maximum_displacement_m: frame_max_disp,
                details,
            });
        }

        receipt["status"] = json!("completed_unvalidated");
        receipt["maximum_displacement_m"] = json!(maximum_displacement_m);
        receipt["results"] = json!(frames.iter().map(|f| f.details.clone()).collect::<Vec<_>>());

        Ok(HeartMechanicsOutput {
            constitutive_model: prep.model,
            frames,
            maximum_displacement_m,
            execution_json: receipt.clone(),
            research_only: true,
        })
    })();

    if let Err(ref err) = outcome {
        receipt["status"] = json!("failed");
        receipt["error"] = json!(err.to_string());
    }
    save_execution_atomic(&output, &receipt)?;

    outcome
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_geom::{
        Point3,
        volume::{TetrahedralMesh, VolumeLimits},
    };
    use std::ffi::OsString;

    fn pa(v: f64) -> Pressure {
        Pressure::new::<uom::si::pressure::pascal>(v)
    }

    fn kg_m3(v: f64) -> MassDensity {
        MassDensity::new::<uom::si::mass_density::kilogram_per_cubic_meter>(v)
    }

    fn sec(v: f64) -> Time {
        Time::new::<uom::si::time::second>(v)
    }

    fn single_tet_fixture() -> (TetrahedralMesh, Vec<u8>, Vec<BoundaryFaceTag>) {
        let points = vec![
            Point3::new(0.0, 0.0, 0.0),
            Point3::new(0.02, 0.0, 0.0),
            Point3::new(0.0, 0.02, 0.0),
            Point3::new(0.0, 0.0, 0.02),
        ];
        let mesh = TetrahedralMesh::new(
            points,
            vec![[0, 1, 2, 3]],
            VolumeLimits::unbounded(),
            || false,
        )
        .unwrap();
        let mut vtu = Vec::new();
        tetgen::write_vtu(&mesh, &mut vtu).unwrap();

        let tags: Vec<BoundaryFaceTag> = mesh
            .boundary_faces()
            .iter()
            .enumerate()
            .map(|(i, bf)| {
                let verts = bf.vertices();
                let tag = if verts
                    .iter()
                    .all(|&v| mesh.vertices_m()[v as usize].z == 0.0)
                {
                    CardiacSurfaceTag::Base
                } else if verts
                    .iter()
                    .all(|&v| mesh.vertices_m()[v as usize].x == 0.0)
                {
                    CardiacSurfaceTag::LvEndo
                } else if verts
                    .iter()
                    .all(|&v| mesh.vertices_m()[v as usize].y == 0.0)
                {
                    CardiacSurfaceTag::RvEndo
                } else {
                    CardiacSurfaceTag::Epi
                };
                BoundaryFaceTag {
                    face_index: i,
                    vertices: verts,
                    tag,
                }
            })
            .collect();

        (mesh, vtu, tags)
    }

    fn single_tet_with_fibers_vtu(mesh: &TetrahedralMesh) -> Vec<u8> {
        let mut xml = mesh_xml(mesh);
        let mut fib = String::new();
        svmp_solid::array(
            &mut fib,
            "Float64",
            "FIB_DIR",
            3,
            [1.0_f64, 0.0, 0.0].into_iter().map(|v| v.to_string()),
        );
        xml = xml.replace("</CellData>", &format!("{fib}</CellData>"));
        xml.into_bytes()
    }

    fn tagged_tet_surface(mesh: &TetrahedralMesh, tags: &[BoundaryFaceTag]) -> TaggedTriangleMesh {
        let triangles: Vec<[u32; 3]> = mesh
            .boundary_faces()
            .iter()
            .map(BoundaryFace::vertices)
            .collect();
        let face_tags = tags.iter().map(|t| Some(t.tag)).collect();
        TaggedTriangleMesh::from_raw_parts(mesh.vertices_m().to_vec(), triangles, face_tags)
            .unwrap()
    }

    #[test]
    fn env_unavailable_errors_are_structured_without_panicking() {
        if env::var_os("HEMO_TETGEN_BIN").is_none() {
            let err = TetgenConfig::from_env().unwrap_err();
            assert_eq!(err.code(), "mesher_unavailable");
        }
        if env::var_os("HEMO_SVMULTIPHYSICS_BIN").is_none() {
            let err = SvMultiPhysicsConfig::from_env().unwrap_err();
            assert_eq!(err.code(), "solver_unavailable");
        }

        let err = TetgenConfig::from_lookup(|_| None).unwrap_err();
        assert_eq!(err.code(), "mesher_unavailable");
        let err =
            TetgenConfig::from_lookup(|_| Some(OsString::from("/nonexistent/tetgen"))).unwrap_err();
        assert_eq!(err.code(), "mesher_unavailable");

        let dir = tempfile::tempdir().unwrap();
        let bin = dir.path().join("svmp");
        fs::write(&bin, b"").unwrap();
        let missing_rt = SvMultiPhysicsConfig::from_lookup(|k| match k {
            "HEMO_SVMULTIPHYSICS_BIN" => Some(bin.as_os_str().to_os_string()),
            _ => None,
        })
        .unwrap_err();
        assert_eq!(missing_rt.code(), "solver_unavailable");

        let missing_libs = SvMultiPhysicsConfig::from_lookup(|k| match k {
            "HEMO_SVMULTIPHYSICS_BIN" => Some(bin.as_os_str().to_os_string()),
            "HEMO_SVMP_RUNTIME_PREFIX" => Some(dir.path().as_os_str().to_os_string()),
            "HEMO_SVMP_LIBRARY_DIRS" => Some(OsString::from("/nonexistent/lib")),
            _ => None,
        })
        .unwrap_err();
        assert_eq!(missing_libs.code(), "solver_unavailable");

        let valid_cfg = SvMultiPhysicsConfig::from_lookup(|k| match k {
            "HEMO_SVMULTIPHYSICS_BIN" => Some(bin.as_os_str().to_os_string()),
            "HEMO_SVMP_RUNTIME_PREFIX" => Some(dir.path().as_os_str().to_os_string()),
            "HEMO_SVMP_LIBRARY_DIRS" => Some(dir.path().as_os_str().to_os_string()),
            _ => None,
        })
        .unwrap();
        assert_eq!(valid_cfg.library_dirs.len(), 1);
    }

    #[test]
    fn mesh_and_mechanics_return_unavailable_when_binary_is_missing() {
        let (mesh, vtu, tags) = single_tet_fixture();
        let surface = tagged_tet_surface(&mesh, &tags);
        let dir = tempfile::tempdir().unwrap();

        let err = mesh_heart_surface(
            &surface,
            TetgenMeshingParams::default(),
            &dir.path().join("mesh"),
            &TetgenConfig {
                binary_path: dir.path().join("missing-tetgen"),
            },
        )
        .unwrap_err();
        assert_eq!(err.code(), "mesher_unavailable");

        let req = HeartMechanicsRequest {
            mesh_vtu_bytes: vtu,
            boundary_tags: tags,
            young_modulus: pa(100_000.0),
            poisson_ratio: 0.3,
            constitutive_model: None,
            dynamics: None,
            lv_pressure: Some(pa(1_500.0)),
            rv_pressure: None,
            active_fiber_stress: None,
            boundaries: None,
        };
        let err = run_heart_mechanics(
            &req,
            &dir.path().join("sim"),
            &SvMultiPhysicsConfig {
                binary_path: dir.path().join("missing-svmp"),
                runtime_prefix: dir.path().to_path_buf(),
                library_dirs: vec![dir.path().to_path_buf()],
                cpu_seconds: 60,
                wall_seconds: 60,
            },
        )
        .unwrap_err();
        assert_eq!(err.code(), "solver_unavailable");
    }

    #[test]
    fn mechanics_validation_enforces_constitutive_dynamics_active_and_bc_rules() {
        let (mesh, vtu, tags) = single_tet_fixture();
        let fib_vtu = single_tet_with_fibers_vtu(&mesh);
        let dir = tempfile::tempdir().unwrap();
        let dummy_cfg = SvMultiPhysicsConfig {
            binary_path: dir.path().join("missing-svmp"),
            runtime_prefix: dir.path().to_path_buf(),
            library_dirs: vec![dir.path().to_path_buf()],
            cpu_seconds: 60,
            wall_seconds: 60,
        };

        // Default model: LinearElastic when no pressure/dynamics/active, NeoHookeanSt91 otherwise
        let linear_req = HeartMechanicsRequest {
            mesh_vtu_bytes: vtu.clone(),
            boundary_tags: tags.clone(),
            young_modulus: pa(50_000.0),
            poisson_ratio: 0.3,
            constitutive_model: None,
            dynamics: None,
            lv_pressure: None,
            rv_pressure: None,
            active_fiber_stress: None,
            boundaries: Some(vec![
                HeartBoundaryGroup {
                    tag: CardiacSurfaceTag::Base,
                    condition: HeartBoundaryCondition::ZeroDisplacement {
                        directions: [true, true, true],
                    },
                },
                HeartBoundaryGroup {
                    tag: CardiacSurfaceTag::LvEndo,
                    condition: HeartBoundaryCondition::normal_traction(pa(-1000.0)),
                },
            ]),
        };
        let prep_linear = prepare_mechanics(&linear_req).unwrap();
        assert_eq!(prep_linear.model, HeartConstitutiveModel::LinearElastic);

        let default_nh_req = HeartMechanicsRequest {
            mesh_vtu_bytes: vtu.clone(),
            boundary_tags: tags.clone(),
            young_modulus: pa(50_000.0),
            poisson_ratio: 0.45,
            constitutive_model: None,
            dynamics: None,
            lv_pressure: Some(pa(1_200.0)),
            rv_pressure: Some(pa(400.0)),
            active_fiber_stress: None,
            boundaries: None,
        };
        let prep_nh = prepare_mechanics(&default_nh_req).unwrap();
        assert_eq!(prep_nh.model, HeartConstitutiveModel::NeoHookeanSt91);
        assert_eq!(prep_nh.resolved_boundaries.len(), 3);

        // NormalTraction rejected with NeoHookeanSt91
        let mut bad = linear_req.clone();
        bad.constitutive_model = Some(HeartConstitutiveModel::NeoHookeanSt91);
        assert_eq!(prepare_mechanics(&bad).unwrap_err().code(), "invalid_input");

        // FollowerPressure rejected with LinearElastic
        let mut bad = default_nh_req.clone();
        bad.constitutive_model = Some(HeartConstitutiveModel::LinearElastic);
        assert_eq!(prepare_mechanics(&bad).unwrap_err().code(), "invalid_input");

        // Dynamics rejected with LinearElastic
        let mut bad = linear_req.clone();
        bad.dynamics = Some(HeartDynamics {
            density: kg_m3(1050.0),
            time_step: sec(0.001),
            number_of_steps: 4,
            output_interval_steps: 2,
            pressure_ramp_duration: sec(0.002),
            nonlinear_relative_tolerance: None,
        });
        assert_eq!(prepare_mechanics(&bad).unwrap_err().code(), "invalid_input");

        // Active fiber stress without dynamics rejected
        let mut bad = default_nh_req.clone();
        bad.active_fiber_stress = Some(HeartActiveFiberStress {
            peak_second_piola_stress: pa(10_000.0),
            ramp_duration: Some(sec(0.002)),
            cycle_period: None,
            fiber_array_name: None,
        });
        assert_eq!(prepare_mechanics(&bad).unwrap_err().code(), "invalid_input");

        // Active fiber stress without FIB_DIR in mesh_vtu rejected
        let mut bad = default_nh_req.clone();
        bad.dynamics = Some(HeartDynamics {
            density: kg_m3(1050.0),
            time_step: sec(0.001),
            number_of_steps: 4,
            output_interval_steps: 2,
            pressure_ramp_duration: sec(0.002),
            nonlinear_relative_tolerance: None,
        });
        bad.active_fiber_stress = Some(HeartActiveFiberStress {
            peak_second_piola_stress: pa(10_000.0),
            ramp_duration: Some(sec(0.002)),
            cycle_period: None,
            fiber_array_name: None,
        });
        assert_eq!(prepare_mechanics(&bad).unwrap_err().code(), "invalid_input");

        // Both ramp_duration and cycle_period rejected
        let mut bad_both = bad.clone();
        bad_both.mesh_vtu_bytes = fib_vtu.clone();
        bad_both.active_fiber_stress = Some(HeartActiveFiberStress {
            peak_second_piola_stress: pa(10_000.0),
            ramp_duration: Some(sec(0.002)),
            cycle_period: Some(sec(0.004)),
            fiber_array_name: None,
        });
        assert_eq!(
            prepare_mechanics(&bad_both).unwrap_err().code(),
            "invalid_input"
        );

        // Valid active fiber stress with FIB_DIR passes preparation & reaches SolverUnavailable
        let mut valid_active = bad;
        valid_active.mesh_vtu_bytes = fib_vtu;
        assert!(prepare_mechanics(&valid_active).is_ok());
        let err =
            run_heart_mechanics(&valid_active, &dir.path().join("out"), &dummy_cfg).unwrap_err();
        assert_eq!(err.code(), "solver_unavailable");
    }

    #[test]
    #[cfg(target_os = "linux")]
    fn tetgen_stub_transfers_exact_tags_across_subdivided_boundary() {
        use std::os::unix::fs::PermissionsExt;

        let (mesh, _, tags) = single_tet_fixture();
        let surface = tagged_tet_surface(&mesh, &tags);
        let root = tempfile::tempdir().unwrap();
        let stub = root.path().join("tetgen_stub");
        // Subdivide the base face [0, 1, 2] with an interior vertex 4 at (0.02/3, 0.02/3, 0)
        // matching anatomy_boundary::tests::face_interior_and_all_new_vertex_triangles_have_verified_parents
        let script = r#"#!/bin/sh
set -eu
cat > surface.1.node <<'EOF'
5 3 0 0
0 0 0 0
1 0.02 0 0
2 0 0.02 0
3 0 0 0.02
4 0.006666666666666667 0.006666666666666667 0
EOF
cat > surface.1.ele <<'EOF'
3 4 0
0 0 1 4 3
1 1 2 4 3
2 2 0 4 3
EOF
"#;
        fs::write(&stub, script).unwrap();
        fs::set_permissions(&stub, fs::Permissions::from_mode(0o700)).unwrap();

        let work = root.path().join("mesh_work");
        let out = mesh_heart_surface(
            &surface,
            TetgenMeshingParams::default(),
            &work,
            &TetgenConfig { binary_path: stub },
        )
        .unwrap();

        assert!(out.research_only);
        assert_eq!(out.node_count, 5);
        assert_eq!(out.cell_count, 3);
        assert_eq!(out.boundary_tags.len(), 6);
        assert_eq!(
            out.boundary_tags
                .iter()
                .filter(|b| b.tag == CardiacSurfaceTag::Base)
                .count(),
            3
        );
        assert_eq!(
            out.boundary_tags
                .iter()
                .filter(|b| b.tag == CardiacSurfaceTag::LvEndo)
                .count(),
            1
        );
        assert_eq!(
            out.boundary_tags
                .iter()
                .filter(|b| b.tag == CardiacSurfaceTag::RvEndo)
                .count(),
            1
        );
        assert_eq!(
            out.boundary_tags
                .iter()
                .filter(|b| b.tag == CardiacSurfaceTag::Epi)
                .count(),
            1
        );
        assert_eq!(
            out.meshing_receipt["result"]["anatomy_mesh_link"]["refined_surface_facets"],
            1
        );
        let decoded = svmp_solid::decode_mesh(&out.mesh_vtu_bytes, &[])
            .unwrap()
            .into_si(1.0, svmp_solid::limits(), || false)
            .unwrap()
            .mesh;
        assert_eq!(decoded.cells().len(), 3);
    }

    #[test]
    #[cfg(target_os = "linux")]
    fn svmultiphysics_stub_runs_transient_active_case_and_validates_frames() {
        use std::os::unix::fs::PermissionsExt;

        let (mesh, _, tags) = single_tet_fixture();
        let fib_vtu = single_tet_with_fibers_vtu(&mesh);
        let root = tempfile::tempdir().unwrap();
        let solver = root.path().join("svmp_stub");

        // Build native-cell-ordered VTU template strings for step 2 and step 4
        let native_cells = svmp_solid::native_cell_order(&mesh);
        let write_result_vtu = |step: u32, time_s: f64, disp_z: f64| -> String {
            let mut xml = format!(
                "<?xml version=\"1.0\"?><VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">{time_s}</DataArray></FieldData><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\"><Points>",
                mesh.vertices_m().len(),
                native_cells.len()
            );
            svmp_solid::array(
                &mut xml,
                "Float64",
                "Points",
                3,
                mesh.vertices_m()
                    .iter()
                    .flat_map(|p| [p.x.to_string(), p.y.to_string(), p.z.to_string()]),
            );
            xml.push_str("</Points><Cells>");
            svmp_solid::array(
                &mut xml,
                "Int32",
                "connectivity",
                1,
                native_cells.iter().flatten().map(u32::to_string),
            );
            svmp_solid::array(
                &mut xml,
                "Int32",
                "offsets",
                1,
                (1..=native_cells.len()).map(|i| (i * 4).to_string()),
            );
            svmp_solid::array(
                &mut xml,
                "UInt8",
                "types",
                1,
                native_cells.iter().map(|_| "10".into()),
            );
            xml.push_str("</Cells><PointData>");
            svmp_solid::array(
                &mut xml,
                "Float64",
                "Displacement",
                3,
                [
                    0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, disp_z,
                ]
                .into_iter()
                .map(|v| v.to_string()),
            );
            svmp_solid::array(
                &mut xml,
                "Float64",
                "Velocity",
                3,
                [0.0; 12].into_iter().map(|v| v.to_string()),
            );
            svmp_solid::array(
                &mut xml,
                "Float64",
                "Acceleration",
                3,
                [0.0; 12].into_iter().map(|v| v.to_string()),
            );
            xml.push_str("</PointData></Piece></UnstructuredGrid></VTKFile>\n");
            let _ = step;
            xml
        };

        let r2 = write_result_vtu(2, 0.002, 0.0001);
        let r4 = write_result_vtu(4, 0.004, 0.0002);
        let script = format!(
            r#"#!/bin/sh
set -eu
test -f solver.xml
test -f mesh.vtu
test -f face-0.vtp
test -f face-1.vtp
test -f pressure-1.dat
test -f active-fiber-stress.dat
mkdir -p 1-procs
cat > 1-procs/result_002.vtu <<'EOF_R2'
{r2}EOF_R2
cat > 1-procs/result_004.vtu <<'EOF_R4'
{r4}EOF_R4
echo " ST 1-1 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]"
echo " ST 2-1s 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]"
echo " ST 3-1 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]"
echo " ST 4-1s 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]"
"#
        );
        fs::write(&solver, script).unwrap();
        fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();

        let req = HeartMechanicsRequest {
            mesh_vtu_bytes: fib_vtu,
            boundary_tags: tags,
            young_modulus: pa(80_000.0),
            poisson_ratio: 0.45,
            constitutive_model: None,
            dynamics: Some(HeartDynamics {
                density: kg_m3(1050.0),
                time_step: sec(0.001),
                number_of_steps: 4,
                output_interval_steps: 2,
                pressure_ramp_duration: sec(0.002),
                nonlinear_relative_tolerance: None,
            }),
            lv_pressure: Some(pa(1_500.0)),
            rv_pressure: None,
            active_fiber_stress: Some(HeartActiveFiberStress {
                peak_second_piola_stress: pa(20_000.0),
                ramp_duration: Some(sec(0.004)),
                cycle_period: None,
                fiber_array_name: None,
            }),
            boundaries: None,
        };

        let cfg = SvMultiPhysicsConfig {
            binary_path: solver,
            runtime_prefix: root.path().to_path_buf(),
            library_dirs: vec![root.path().to_path_buf()],
            cpu_seconds: 60,
            wall_seconds: 60,
        };
        let work = root.path().join("sim_work");
        let out = run_heart_mechanics(&req, &work, &cfg).unwrap();

        assert!(out.research_only);
        assert_eq!(
            out.constitutive_model,
            HeartConstitutiveModel::NeoHookeanSt91
        );
        assert_eq!(out.frames.len(), 2);
        assert_eq!(out.frames[0].step, 2);
        assert_eq!(out.frames[1].step, 4);
        assert!((out.maximum_displacement_m - 0.0002).abs() < 1e-12);
        assert_eq!(out.execution_json["status"], "completed_unvalidated");
        assert_eq!(out.execution_json["research_only"], true);
        assert!(work.join("case.json").is_file());
        assert!(work.join("native/solver.xml").is_file());
        assert!(work.join("native/1-procs/result_004.vtu").is_file());

        // Zero-exit solver without output files returns ExecutionFailed and persists failed receipt
        let empty_solver = root.path().join("svmp_empty");
        fs::write(&empty_solver, "#!/bin/sh\nexit 0\n").unwrap();
        fs::set_permissions(&empty_solver, fs::Permissions::from_mode(0o700)).unwrap();
        let bad_work = root.path().join("sim_fail");
        let err = run_heart_mechanics(
            &req,
            &bad_work,
            &SvMultiPhysicsConfig {
                binary_path: empty_solver,
                ..cfg
            },
        )
        .unwrap_err();
        assert_eq!(err.code(), "execution_failed");
        let receipt: Value =
            serde_json::from_slice(&fs::read(bad_work.join("execution.json")).unwrap()).unwrap();
        assert_eq!(receipt["status"], "failed");
    }
}
