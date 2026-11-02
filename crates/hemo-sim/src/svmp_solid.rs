//! Native static linear/finite-strain elasticity with explicit SI inputs.
//! Native process success and output decoding are not physical validation.
use super::*;
use hemo_geom::volume::{BoundaryFace, TetrahedralMesh, VolumeLimits};
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};
use std::{collections::BTreeSet, ffi::OsString, fmt::Write as _};

const MESH_BYTES: u64 = 100_000_000;
const FACE_COMPLEX_SCHEMA: &str = "heart-native-solid-face-complex-v1";
const NEO_HOOKEAN_SCHEMA: &str = "heart-native-neo-hookean-solid-case-v1";

#[derive(Clone, Copy, Default, PartialEq, serde::Deserialize, serde::Serialize)]
#[serde(rename_all = "snake_case")]
pub(super) enum ConstitutiveModel {
    #[default]
    LinearElastic,
    NeoHookeanSt91,
}
impl ConstitutiveModel {
    pub fn schema(self) -> &'static str {
        match self {
            Self::LinearElastic => "heart-native-solid-case-v1",
            Self::NeoHookeanSt91 => NEO_HOOKEAN_SCHEMA,
        }
    }
    pub fn physics(self) -> &'static str {
        match self {
            Self::LinearElastic => {
                "static isotropic small-strain linear elasticity; zero density; pseudo-time only"
            }
            Self::NeoHookeanSt91 => {
                "static isotropic finite-strain split neo-Hookean with ST91 volumetric penalty; zero density; pseudo-time only; supplied geometry is the asserted stress-free reference"
            }
        }
    }
}
const GAMG_OPTIONS: &str = "-ksp_type gmres\n-ksp_gmres_restart 100\n-ksp_max_it 2000\n-ksp_rtol 1e-12\n-ksp_atol 1e-18\n-pc_type gamg\n-pc_gamg_type agg\n-ksp_error_if_not_converged\n-on_error_abort\n-ksp_converged_reason\n-ksp_view\n-vec_type standard\n-mat_type aij\n";
const ILU_OPTIONS: &str = "-ksp_type gmres\n-ksp_gmres_restart 100\n-ksp_max_it 2000\n-ksp_rtol 1e-12\n-ksp_atol 1e-18\n-pc_type ilu\n-pc_factor_levels 1\n-pc_factor_mat_ordering_type nd\n-ksp_error_if_not_converged\n-on_error_abort\n-ksp_converged_reason\n-ksp_view\n-vec_type standard\n-mat_type aij\n";

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Case {
    schema: String,
    mesh: PathBuf,
    coordinate_units: String,
    young_modulus_pa: f64,
    poisson_ratio: f64,
    boundaries: Vec<Boundary>,
    #[serde(default)]
    dynamics: Option<svmp_solid_transient::Dynamics>,
    #[serde(default)]
    active_fiber_stress: Option<svmp_solid_active::ActiveFiberStress>,
}
impl Case {
    fn model(&self) -> ConstitutiveModel {
        if [
            NEO_HOOKEAN_SCHEMA,
            svmp_solid_transient::SCHEMA,
            svmp_solid_active::SCHEMA,
        ]
        .contains(&self.schema.as_str())
        {
            ConstitutiveModel::NeoHookeanSt91
        } else {
            ConstitutiveModel::LinearElastic
        }
    }
    fn physics(&self) -> &'static str {
        if self.active_fiber_stress.is_some() {
            svmp_solid_active::PHYSICS
        } else if self.dynamics.is_some() {
            svmp_solid_transient::PHYSICS
        } else {
            self.model().physics()
        }
    }
    fn saved_steps(&self) -> Vec<u32> {
        self.dynamics
            .as_ref()
            .map_or_else(|| vec![1, 2], |d| d.saved_steps())
    }
}

#[derive(serde::Deserialize)]
struct Boundary {
    /// Zero-based vertex indices in the source mesh. Winding is reconstructed.
    faces: Vec<[u32; 3]>,
    #[serde(flatten)]
    condition: Condition,
}

#[derive(serde::Deserialize)]
#[serde(tag = "type", deny_unknown_fields)]
enum Condition {
    #[serde(rename = "zero_displacement")]
    Fixed { directions: [bool; 3] },
    #[serde(rename = "normal_traction")]
    Traction { outward_pa: f64 },
    /// Positive pressure acts inward on the current, deformed surface.
    #[serde(rename = "follower_pressure")]
    FollowerPressure { pressure_pa: f64 },
}

pub(super) fn limits() -> VolumeLimits {
    VolumeLimits::unbounded()
}

pub(super) fn decode_mesh(
    bytes: &[u8],
    fields: &[PointArrayRequest<'_>],
) -> Result<hemo_io::vtu::TetrahedralSource> {
    Ok(read_tetrahedral(bytes, fields, vtu_limits(), || false)?)
}

pub(super) fn vtu_limits() -> VtuLimits {
    VtuLimits {
        input_bytes: MESH_BYTES as usize,
        decoded_bytes: 250_000_000,
        vertices: usize::MAX,
        cells: usize::MAX,
        selected_arrays: 4,
    }
}

fn key(mut face: [u32; 3]) -> [u32; 3] {
    face.sort_unstable();
    face
}

pub(super) fn native_cell_order(mesh: &TetrahedralMesh) -> Vec<[u32; 4]> {
    mesh.cells()
        .iter()
        .map(|c| {
            let p = c.map(|v| mesh.vertices_m()[v as usize]);
            let edge = |i: usize| [p[i].x - p[0].x, p[i].y - p[0].y, p[i].z - p[0].z];
            let [a, b, d] = [edge(1), edge(2), edge(3)];
            let determinant = a[0] * (b[1] * d[2] - b[2] * d[1])
                - a[1] * (b[0] * d[2] - b[2] * d[0])
                + a[2] * (b[0] * d[1] - b[1] * d[0]);
            let mut result = *c;
            if determinant > 0.0 {
                result.swap(0, 1);
            }
            result
        })
        .collect()
}

fn admit(case: &Case, mesh: &TetrahedralMesh) -> Result<Vec<Vec<BoundaryFace>>> {
    if ![
        "heart-native-solid-case-v1",
        FACE_COMPLEX_SCHEMA,
        NEO_HOOKEAN_SCHEMA,
        svmp_solid_transient::SCHEMA,
        svmp_solid_active::SCHEMA,
    ]
    .contains(&case.schema.as_str())
        || case.coordinate_units != "m"
        || !case.young_modulus_pa.is_finite()
        || !(1.0..=1e12).contains(&case.young_modulus_pa)
        || !case.poisson_ratio.is_finite()
        || !(-0.9..=0.49).contains(&case.poisson_ratio)
        || case.boundaries.is_empty()
        || case.boundaries.len() > 64
    {
        return Err("invalid static solid schema, SI units, material or boundary count".into());
    }
    if [svmp_solid_transient::SCHEMA, svmp_solid_active::SCHEMA].contains(&case.schema.as_str())
        != case.dynamics.is_some()
    {
        return Err(
            "transient neo-Hookean schema and explicit dynamics must be selected together".into(),
        );
    }
    if let Some(d) = &case.dynamics {
        d.validate()?;
    }
    if (case.schema == svmp_solid_active::SCHEMA) != case.active_fiber_stress.is_some() {
        return Err(
            "active schema and explicit active fiber stress must be selected together".into(),
        );
    }
    if let Some(a) = &case.active_fiber_stress {
        a.validate(
            case.dynamics
                .as_ref()
                .ok_or("active stress requires explicit dynamics")?,
        )?;
    }
    let boundary: HashMap<_, _> = mesh
        .boundary_faces()
        .iter()
        .map(|f| (key(f.vertices()), *f))
        .collect();
    // Every independent solid must have its own six rigid modes removed.
    let mut parent: Vec<_> = (0..mesh.vertices_m().len()).collect();
    let mut used = vec![false; parent.len()];
    fn root(parent: &mut [usize], mut a: usize) -> usize {
        while parent[a] != a {
            parent[a] = parent[parent[a]];
            a = parent[a];
        }
        a
    }
    for cell in mesh.cells() {
        for &v in cell {
            used[v as usize] = true;
        }
        for &v in &cell[1..] {
            let a = root(&mut parent, cell[0] as usize);
            let b = root(&mut parent, v as usize);
            parent[b] = a;
        }
    }
    if used.iter().any(|v| !*v) {
        return Err("solid contains unused vertices".into());
    }
    let components: Vec<_> = (0..parent.len()).map(|i| root(&mut parent, i)).collect();
    let mut assigned = BTreeSet::new();
    let mut fixed = BTreeSet::new();
    let mut groups = Vec::new();
    let mut loaded = case.active_fiber_stress.is_some();
    for group in &case.boundaries {
        if group.faces.is_empty() || group.faces.len() > boundary.len() {
            return Err("empty or oversized boundary group".into());
        }
        match group.condition {
            Condition::Fixed { directions } => {
                if !directions.iter().any(|x| *x) {
                    return Err("zero_displacement needs at least one direction".into());
                }
            }
            Condition::Traction { outward_pa } => {
                if case.model() != ConstitutiveModel::LinearElastic {
                    return Err(
                        "finite-strain pressure must explicitly use follower_pressure".into(),
                    );
                }
                if !outward_pa.is_finite() || outward_pa.abs() > 1e10 || outward_pa == 0.0 {
                    return Err("nonzero finite traction within 1e10 Pa required".into());
                }
                loaded = true;
            }
            Condition::FollowerPressure { pressure_pa } => {
                if case.model() != ConstitutiveModel::NeoHookeanSt91
                    || !pressure_pa.is_finite()
                    || pressure_pa.abs() > 1e10
                    || pressure_pa == 0.
                {
                    return Err("follower_pressure requires the neo-Hookean case and finite nonzero signed pressure within 1e10 Pa".into());
                }
                loaded = true;
            }
        }
        let mut faces = Vec::new();
        for face in &group.faces {
            let face_key = key(*face);
            let matched = boundary
                .get(&face_key)
                .ok_or("face is not a volume boundary")?;
            if !assigned.insert(face_key) {
                return Err("boundary face assigned more than once".into());
            }
            if let Condition::Fixed { directions } = group.condition {
                for &v in face {
                    for (axis, enabled) in directions.iter().enumerate() {
                        if *enabled {
                            fixed.insert((v, axis));
                        }
                    }
                }
            }
            faces.push(*matched);
        }
        groups.push(faces);
    }
    let mut component_constraints = HashMap::<usize, BTreeSet<(u32, usize)>>::new();
    for &component in &components {
        component_constraints.entry(component).or_default();
    }
    for &(v, axis) in &fixed {
        component_constraints
            .get_mut(&components[v as usize])
            .expect("known component")
            .insert((v, axis));
    }
    if !loaded
        || component_constraints
            .values()
            .any(|fixed| rigid_rank(mesh, fixed) != 6)
    {
        return Err(
            "a nonzero load and constraints removing all six rigid modes in each connected component are required".into(),
        );
    }
    if case.schema == FACE_COMPLEX_SCHEMA {
        // Vertex/edge-only attachments cannot be relied on to remove relative
        // rigid modes. Require each whole-face-connected body to be supported.
        let mut parent: Vec<_> = (0..mesh.cells().len()).collect();
        let mut faces = Vec::with_capacity(mesh.cells().len() * 4);
        for (i, cell) in mesh.cells().iter().enumerate() {
            for omitted in 0..4 {
                let mut face = [0; 3];
                let mut k = 0;
                for (j, &v) in cell.iter().enumerate() {
                    if j != omitted {
                        face[k] = v;
                        k += 1;
                    }
                }
                faces.push((key(face), i));
            }
        }
        faces.sort_unstable();
        for pair in faces.windows(2) {
            if pair[0].0 == pair[1].0 {
                let a = root(&mut parent, pair[0].1);
                let b = root(&mut parent, pair[1].1);
                parent[b] = a;
            }
        }
        drop(faces);
        let mut supported = HashMap::<usize, BTreeSet<(u32, usize)>>::new();
        for (i, cell) in mesh.cells().iter().enumerate() {
            let group = supported.entry(root(&mut parent, i)).or_default();
            for &v in cell {
                for axis in 0..3 {
                    if fixed.contains(&(v, axis)) {
                        group.insert((v, axis));
                    }
                }
            }
        }
        if supported.values().any(|group| rigid_rank(mesh, group) != 6) {
            return Err("solid face complex needs six constrained rigid modes in every face-connected body; edge/point attachment is insufficient".into());
        }
    }
    Ok(groups)
}

fn boundary_edge_statistics(mesh: &TetrahedralMesh) -> Value {
    let mut edges = HashMap::<[u32; 2], usize>::new();
    for face in mesh.boundary_faces() {
        let [a, b, c] = face.vertices();
        for mut edge in [[a, b], [b, c], [c, a]] {
            edge.sort_unstable();
            *edges.entry(edge).or_default() += 1;
        }
    }
    json!({"boundary_edges":edges.len(),"edges_without_two_boundary_faces":edges.values().filter(|&&n|n!=2).count(),"maximum_boundary_faces_per_edge":edges.values().max().copied().unwrap_or(0),"boundary_vertex_manifoldness_certified":false})
}

pub(super) fn admit_case_bytes(bytes: &[u8], mesh: &TetrahedralMesh) -> Result<()> {
    let unique = serde_json::from_slice::<Unique>(bytes)?.0;
    let case: Case = serde_json::from_value(unique)?;
    admit(&case, mesh)?;
    Ok(())
}

fn rigid_rank(mesh: &TetrahedralMesh, fixed: &BTreeSet<(u32, usize)>) -> usize {
    let Some(&(first, _)) = fixed.first() else {
        return 0;
    };
    let p0 = mesh.vertices_m()[first as usize];
    let scale = fixed
        .iter()
        .map(|&(v, _)| &mesh.vertices_m()[v as usize])
        .fold(0.0_f64, |s, p| {
            s.max((p.x - p0.x).abs())
                .max((p.y - p0.y).abs())
                .max((p.z - p0.z).abs())
        })
        .max(f64::MIN_POSITIVE);
    let mut basis: Vec<(usize, [f64; 6])> = Vec::new();
    for &(node, axis) in fixed {
        let p = mesh.vertices_m()[node as usize];
        let [x, y, z] = [
            (p.x - p0.x) / scale,
            (p.y - p0.y) / scale,
            (p.z - p0.z) / scale,
        ];
        let mut row = match axis {
            0 => [1.0, 0.0, 0.0, 0.0, z, -y],
            1 => [0.0, 1.0, 0.0, -z, 0.0, x],
            _ => [0.0, 0.0, 1.0, y, -x, 0.0],
        };
        for &(pivot, b) in &basis {
            let a = row[pivot];
            for j in 0..6 {
                row[j] -= a * b[j];
            }
        }
        if let Some(pivot) = row.iter().position(|x| x.abs() > 1e-10) {
            let a = row[pivot];
            for x in &mut row {
                *x /= a;
            }
            basis.push((pivot, row));
            basis.sort_by_key(|x| x.0);
        }
        if basis.len() == 6 {
            break;
        }
    }
    basis.len()
}

pub(super) fn array(
    xml: &mut String,
    kind: &str,
    name: &str,
    components: usize,
    values: impl Iterator<Item = String>,
) {
    write!(xml, "<DataArray type=\"{kind}\" Name=\"{name}\" NumberOfComponents=\"{components}\" format=\"ascii\">").unwrap();
    for value in values {
        write!(xml, "{value} ").unwrap();
    }
    xml.push_str("</DataArray>\n");
}

fn mesh_xml(mesh: &TetrahedralMesh) -> String {
    let mut xml = format!(
        "<?xml version=\"1.0\"?><VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\"><Points>",
        mesh.vertices_m().len(),
        mesh.cells().len()
    );
    array(
        &mut xml,
        "Float64",
        "Points",
        3,
        mesh.vertices_m()
            .iter()
            .flat_map(|p| [p.x.to_string(), p.y.to_string(), p.z.to_string()]),
    );
    xml.push_str("</Points><Cells>");
    array(
        &mut xml,
        "Int32",
        "connectivity",
        1,
        mesh.cells().iter().flatten().map(u32::to_string),
    );
    array(
        &mut xml,
        "Int32",
        "offsets",
        1,
        (1..=mesh.cells().len()).map(|i| (i * 4).to_string()),
    );
    array(
        &mut xml,
        "UInt8",
        "types",
        1,
        mesh.cells().iter().map(|_| "10".into()),
    );
    xml.push_str("</Cells><PointData>");
    array(
        &mut xml,
        "Int32",
        "GlobalNodeID",
        1,
        (1..=mesh.vertices_m().len()).map(|i| i.to_string()),
    );
    xml.push_str("</PointData><CellData>");
    array(
        &mut xml,
        "Int32",
        "GlobalElementID",
        1,
        (1..=mesh.cells().len()).map(|i| i.to_string()),
    );
    xml.push_str("</CellData></Piece></UnstructuredGrid></VTKFile>\n");
    xml
}

pub(super) fn face_xml(mesh: &TetrahedralMesh, faces: &[BoundaryFace]) -> String {
    let nodes: BTreeSet<_> = faces.iter().flat_map(BoundaryFace::vertices).collect();
    let ids: HashMap<_, _> = nodes.iter().enumerate().map(|(i, n)| (*n, i)).collect();
    let mut xml = format!(
        "<?xml version=\"1.0\"?><VTKFile type=\"PolyData\" version=\"0.1\" byte_order=\"LittleEndian\"><PolyData><Piece NumberOfPoints=\"{}\" NumberOfPolys=\"{}\" NumberOfVerts=\"0\" NumberOfLines=\"0\" NumberOfStrips=\"0\"><Points>",
        nodes.len(),
        faces.len()
    );
    array(
        &mut xml,
        "Float64",
        "Points",
        3,
        nodes.iter().flat_map(|&n| {
            let p = mesh.vertices_m()[n as usize];
            [p.x.to_string(), p.y.to_string(), p.z.to_string()]
        }),
    );
    xml.push_str("</Points><Polys>");
    array(
        &mut xml,
        "Int32",
        "connectivity",
        1,
        faces
            .iter()
            .flat_map(BoundaryFace::vertices)
            .map(|n| ids[&n].to_string()),
    );
    array(
        &mut xml,
        "Int32",
        "offsets",
        1,
        (1..=faces.len()).map(|i| (i * 3).to_string()),
    );
    xml.push_str("</Polys><PointData>");
    array(
        &mut xml,
        "Int32",
        "GlobalNodeID",
        1,
        nodes.iter().map(|n| (n + 1).to_string()),
    );
    xml.push_str("</PointData><CellData>");
    array(
        &mut xml,
        "Int32",
        "GlobalElementID",
        1,
        faces.iter().map(|f| (f.cell() + 1).to_string()),
    );
    xml.push_str("</CellData></Piece></PolyData></VTKFile>\n");
    xml
}

fn solver_xml(case: &Case) -> String {
    let mut xml = String::from(
        "<?xml version=\"1.0\"?><svMultiPhysicsFile version=\"0.1\"><GeneralSimulationParameters><Continue_previous_simulation>0</Continue_previous_simulation><Number_of_spatial_dimensions>3</Number_of_spatial_dimensions><Number_of_time_steps>2</Number_of_time_steps><Time_step_size>1</Time_step_size><Spectral_radius_of_infinite_time_step>0</Spectral_radius_of_infinite_time_step><Save_results_to_VTK_format>true</Save_results_to_VTK_format><Name_prefix_of_saved_VTK_files>result</Name_prefix_of_saved_VTK_files><Increment_in_saving_VTK_files>1</Increment_in_saving_VTK_files><Start_saving_after_time_step>1</Start_saving_after_time_step><Increment_in_saving_restart_files>2</Increment_in_saving_restart_files><Verbose>1</Verbose><Warning>1</Warning><Debug>0</Debug></GeneralSimulationParameters><Add_mesh name=\"solid\"><Mesh_file_path>mesh.vtu</Mesh_file_path>",
    );
    for i in 0..case.boundaries.len() {
        write!(
            xml,
            "<Add_face name=\"b{i}\"><Face_file_path>face-{i}.vtp</Face_file_path></Add_face>"
        )
        .unwrap();
    }
    if case.model() == ConstitutiveModel::NeoHookeanSt91 {
        write!(xml,"</Add_mesh><Add_equation type=\"struct\"><Coupled>true</Coupled><Min_iterations>3</Min_iterations><Max_iterations>32</Max_iterations><Tolerance>1e-10</Tolerance><Density>0</Density><Elasticity_modulus>{}</Elasticity_modulus><Poisson_ratio>{}</Poisson_ratio><Constitutive_model type=\"neoHookean\"></Constitutive_model><Dilational_penalty_model>ST91</Dilational_penalty_model><LS type=\"GMRES\"><Linear_algebra type=\"fsils\"><Preconditioner>fsils</Preconditioner></Linear_algebra><Tolerance>1e-12</Tolerance><Absolute_tolerance>1e-18</Absolute_tolerance><Max_iterations>2000</Max_iterations></LS><Output type=\"Spatial\"><Displacement>true</Displacement><VonMises_stress>true</VonMises_stress><Jacobian>true</Jacobian><Cauchy_stress>true</Cauchy_stress></Output>",case.young_modulus_pa,case.poisson_ratio).unwrap();
    } else {
        write!(xml,"</Add_mesh><Add_equation type=\"linear_elasticity\"><Coupled>true</Coupled><Min_iterations>1</Min_iterations><Max_iterations>12</Max_iterations><Tolerance>1e-10</Tolerance><Density>0</Density><Elasticity_modulus>{}</Elasticity_modulus><Poisson_ratio>{}</Poisson_ratio><LS type=\"CG\"><Linear_algebra type=\"fsils\"><Preconditioner>fsils</Preconditioner></Linear_algebra><Tolerance>1e-12</Tolerance><Absolute_tolerance>1e-18</Absolute_tolerance><Max_iterations>2000</Max_iterations></LS><Output type=\"Spatial\"><Displacement>true</Displacement><VonMises_stress>true</VonMises_stress></Output>",case.young_modulus_pa,case.poisson_ratio).unwrap();
    }
    for (i, b) in case.boundaries.iter().enumerate() {
        write!(xml, "<Add_BC name=\"b{i}\">").unwrap();
        match b.condition {
            Condition::Fixed{directions:d} => write!(xml,"<Type>Dir</Type><Value>0</Value><Effective_direction>({}, {}, {})</Effective_direction><Impose_on_state_variable_integral>true</Impose_on_state_variable_integral><Zero_out_perimeter>false</Zero_out_perimeter>",u8::from(d[0]),u8::from(d[1]),u8::from(d[2])).unwrap(),
            Condition::Traction{outward_pa} => write!(xml,"<Type>Neu</Type><Value>{}</Value></Add_BC>", -outward_pa).unwrap(),
            Condition::FollowerPressure{pressure_pa} => {
                if case.dynamics.is_some() {
                    write!(xml,"<Type>Neu</Type><Time_dependence>Unsteady</Time_dependence><Temporal_values_file_path>pressure-{i}.dat</Temporal_values_file_path><Ramp_function>true</Ramp_function><Follower_pressure_load>true</Follower_pressure_load></Add_BC>").unwrap();
                } else {
                    write!(xml,"<Type>Neu</Type><Value>{}</Value><Follower_pressure_load>true</Follower_pressure_load></Add_BC>", pressure_pa).unwrap();
                }
            },
        }
        if matches!(b.condition, Condition::Fixed { .. }) {
            xml.push_str("</Add_BC>");
        }
    }
    xml.push_str("</Add_equation></svMultiPhysicsFile>\n");
    let xml = if let Some(d) = &case.dynamics {
        d.configure_xml(xml)
    } else {
        xml
    };
    if let Some(a) = &case.active_fiber_stress {
        a.configure_xml(xml)
    } else {
        xml
    }
}

fn save(output: &Path, receipt: &Value) -> Result<()> {
    write_json(&output.join("execution.next.json"), receipt)?;
    fs::rename(
        output.join("execution.next.json"),
        output.join("execution.json"),
    )?;
    Ok(())
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!(
            "Usage: hemo-sim solid-3d --solver SVMULTIPHYSICS --case CASE.json --runtime-prefix OPENMPI_PREFIX --library-dir DIR [--library-dir DIR ...] --output NEW_DIRECTORY [--build-record BUILD.json] [--linear-backend fsils|petsc-gamg|petsc-ilu] [--resource-profile standard|anatomy] [--cancel-file FILE]\nLinux native linear or neo-Hookean/ST91 solids. Static profiles use two massless pseudo-steps. An explicit transient neo-Hookean case with dynamics adds positive reference density, physical time step, number_of_steps, output_interval_steps and pressure_ramp_seconds; every step must converge and 2..1024 saved displacement/velocity/acceleration VTUs are retained. Finite-strain loads use signed follower_pressure in Pa; positive pressure points inward on the deformed surface. SI metre mesh, Pa material/loads, zero displacement constraints that remove all six rigid modes separately in each connected solid. Stress-free reference, density, time controls and isotropic material are caller assertions, not patient-specific tissue identification. Transient integration uses generalized-alpha spectral radius 0.5 and aligns prescribed pressure with its force stage. The report JSON indexes saved physical-time frames; the HTML shows the final frame. Optional active_fiber_stress in the explicit active transient schema adds a prescribed second-Piola fiber-stress ramp or repeating raised-cosine cycle using caller-supplied LPS directions, either uniform or a three-component source VTU cell array; no electrical activation or inferred tissue properties. Retains input mesh, boundaries, solver inputs/logs, both results and a report. Completion is not physical or clinical validation. Resource profiles: standard 90 CPU/120 wall seconds, anatomy 600 CPU/660 wall seconds; both 8 GiB. Optional positive --cpu-seconds/--wall-seconds override time budgets, with wall >= CPU. PETSc backends are experimental. The explicit heart-native-solid-face-complex-v1 case schema permits singular boundary edges/vertices for local solid research only and requires six constrained rigid modes per face-connected body; default manifold and exam admission remain strict. Cancellation kills and reaps the native child. See docs/native-solid.md."
        );
        return Ok(());
    }
    if !cfg!(target_os = "linux") {
        return Err("solid-3d currently requires Linux".into());
    }
    let mut options = HashMap::new();
    let mut libraries = Vec::new();
    let mut iter = args.iter();
    while let Some(k) = iter.next() {
        let k = k.to_str().ok_or("invalid option")?;
        let v = iter.next().ok_or("missing option value")?;
        if k == "--library-dir" {
            let p = Path::new(v).canonicalize()?;
            if !p.is_dir() || libraries.len() == 8 || libraries.contains(&p) {
                return Err("invalid or duplicate library directory".into());
            }
            libraries.push(p);
        } else if ![
            "--solver",
            "--case",
            "--runtime-prefix",
            "--output",
            "--build-record",
            "--linear-backend",
            "--cancel-file",
            "--resource-profile",
            "--cpu-seconds",
            "--wall-seconds",
        ]
        .contains(&k)
            || options.insert(k, v).is_some()
        {
            return Err("unknown or duplicate option".into());
        }
    }
    if options.len()
        != 4 + usize::from(options.contains_key("--build-record"))
            + usize::from(options.contains_key("--linear-backend"))
            + usize::from(options.contains_key("--cancel-file"))
            + usize::from(options.contains_key("--resource-profile"))
            + usize::from(options.contains_key("--cpu-seconds"))
            + usize::from(options.contains_key("--wall-seconds"))
        || libraries.is_empty()
        || !["--solver", "--case", "--runtime-prefix", "--output"]
            .iter()
            .all(|k| options.contains_key(k))
    {
        return Err("see solid-3d --help".into());
    }
    let backend = options
        .get("--linear-backend")
        .map(|v| v.to_str().ok_or("invalid linear backend"))
        .transpose()?
        .unwrap_or("fsils");
    let profile = options
        .get("--resource-profile")
        .map(|v| v.to_str().ok_or("invalid resource profile"))
        .transpose()?
        .unwrap_or("standard");
    let (mut cpu_seconds, mut wall_seconds) = match profile {
        "standard" => (90u64, 120u64),
        "anatomy" => (600, 660),
        _ => return Err("resource profile must be standard or anatomy".into()),
    };
    for (name, value) in [
        ("--cpu-seconds", &mut cpu_seconds),
        ("--wall-seconds", &mut wall_seconds),
    ] {
        if let Some(raw) = options.get(name) {
            let seconds = raw.to_str().ok_or("invalid time budget")?.parse::<u32>()?;
            if seconds == 0 {
                return Err("positive time budget required".into());
            }
            *value = u64::from(seconds);
        }
    }
    if wall_seconds < cpu_seconds {
        return Err("wall budget must be at least the CPU budget".into());
    }
    if !["fsils", "petsc-gamg", "petsc-ilu"].contains(&backend) {
        return Err("linear backend must be fsils, petsc-gamg or petsc-ilu".into());
    }
    let petsc_options = if backend == "petsc-ilu" {
        ILU_OPTIONS
    } else {
        GAMG_OPTIONS
    };
    let cancel_file = options
        .get("--cancel-file")
        .map(|p| PathBuf::from(p.as_os_str()));
    let case_path = Path::new(options["--case"]).canonicalize()?;
    // Generated cases contain geometry-sized boundary face lists, in addition
    // to the separately bounded small material/selector setup.
    let case_bytes = bounded_file(&case_path, MESH_BYTES)?;
    let unique = serde_json::from_slice::<Unique>(&case_bytes)?.0;
    let case: Case = serde_json::from_value(unique)?;
    let mesh_bytes = bounded_file(
        &case_path
            .parent()
            .ok_or("invalid case path")?
            .join(&case.mesh),
        MESH_BYTES,
    )?;
    let source = decode_mesh(&mesh_bytes, &[])?;
    let imported = if case.schema == FACE_COMPLEX_SCHEMA {
        source.into_si_solid_face_complex(1.0, limits(), || false)?
    } else {
        source.into_si(1.0, limits(), || false)?
    };
    let mesh = &imported.mesh;
    let groups = admit(&case, mesh)?;
    let fibers = case
        .active_fiber_stress
        .as_ref()
        .map(|a| a.field(&mesh_bytes, mesh.cells().len()))
        .transpose()?;
    let solver = Path::new(options["--solver"]).canonicalize()?;
    let solver_hash = digest(&bounded_file(&solver, MAX_OUTPUT)?);
    let runtime = Path::new(options["--runtime-prefix"]).canonicalize()?;
    if !runtime.is_dir() {
        return Err("runtime prefix must be a directory".into());
    }
    let library_path = env::join_paths(&libraries)?;
    let build = options
        .get("--build-record")
        .map(|p| bounded_file(Path::new(p), MAX_INPUT))
        .transpose()?;
    let context = build
        .as_deref()
        .map(|b| svmp_pipe::build_context(b, &solver_hash))
        .transpose()?;
    let petsc_context = if backend != "fsils" {
        let bytes = build
            .as_deref()
            .ok_or("PETSc requires the matching source-build record")?;
        let record = serde_json::from_slice::<Unique>(bytes)?.0;
        let p = record["petsc"]["library_path"]
            .as_str()
            .ok_or("build record has no PETSc library")?;
        let library = Path::new(p).canonicalize()?;
        if record["petsc"]["library_sha256"] != digest(&bounded_file(&library, MAX_OUTPUT)?)
            || !libraries
                .iter()
                .any(|p| Some(p.as_path()) == library.parent())
        {
            return Err("PETSc library identity or declared library directory mismatch".into());
        }
        Some(record["petsc"].clone())
    } else {
        None
    };
    let output = Path::new(options["--output"]);
    private_dir(output)?;
    let output = output.canonicalize()?;
    private_file(&output.join("case.json"))?.write_all(&case_bytes)?;
    private_file(&output.join("source.vtu"))?.write_all(&mesh_bytes)?;
    if let Some(b) = build {
        private_file(&output.join("build-record.json"))?.write_all(&b)?;
    }
    let work = output.join("native");
    private_dir(&work)?;
    let mut inputs = vec![
        (
            "mesh.vtu".to_string(),
            if let Some(f) = &fibers {
                f.attach_to_native_mesh(mesh_xml(mesh))
            } else {
                mesh_xml(mesh)
            },
        ),
        (
            "solver.xml".into(),
            if backend != "fsils" {
                solver_xml(&case).replace("<Linear_algebra type=\"fsils\"><Preconditioner>fsils</Preconditioner></Linear_algebra>","<Linear_algebra type=\"petsc\"><Preconditioner>petsc-rcs</Preconditioner><Assembly>fsils</Assembly></Linear_algebra>")
            } else {
                solver_xml(&case)
            },
        ),
    ];
    if backend != "fsils" {
        inputs.push(("petsc-options.inp".into(), petsc_options.into()));
    }
    for (i, faces) in groups.iter().enumerate() {
        inputs.push((format!("face-{i}.vtp"), face_xml(mesh, faces)));
    }
    if let Some(d) = &case.dynamics {
        for (i, b) in case.boundaries.iter().enumerate() {
            if let Condition::FollowerPressure { pressure_pa } = b.condition {
                inputs.push((format!("pressure-{i}.dat"), d.pressure_series(pressure_pa)));
            }
        }
    }
    if let Some(a) = &case.active_fiber_stress {
        inputs.push((
            "active-fiber-stress.dat".into(),
            a.temporal_series(case.dynamics.as_ref().ok_or("active dynamics missing")?),
        ));
    }
    for (name, data) in &inputs {
        private_file(&work.join(name))?.write_all(data.as_bytes())?;
    }
    let mut receipt = json!({"schema":"heart-native-solid-run-v1","status":"running","physics":case.model().physics(),"coordinate_units":"m","stress_units":"Pa","displacement_units":"m","solver_sha256":solver_hash,"runner_sha256":digest(&bounded_file(&env::current_exe()?,MAX_OUTPUT)?),"case_sha256":digest(&case_bytes),"source_mesh_sha256":digest(&mesh_bytes),"vertices":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"boundary_faces":mesh.boundary_faces().len(),"young_modulus_pa":case.young_modulus_pa,"poisson_ratio":case.poisson_ratio,"runtime_prefix_asserted":runtime,"library_directories_asserted":libraries,"source_build":context,"inputs":inputs.iter().map(|(p,b)|json!({"file":format!("native/{p}"),"sha256":digest(b.as_bytes())})).collect::<Vec<_>>(),"limits":{"wall_seconds":120,"cpu_seconds":90,"address_space_bytes":8589934592u64,"file_bytes":MAX_OUTPUT},"acceptance":"not_evaluated","coordinate_correspondence":"exact source order and connectivity; coordinates equal source Float64 values or their exact Float32 conversion; native cell-local order follows pinned check_tet_conn (swap vertices 0/1 for positive determinant)","limitations":"Mesh topology and output order/finite fields are checked, but nonadjacent intersections, mesh quality, solution accuracy, stress recovery and physiological suitability are not certified. Source/build records are not authenticated. Runtime libraries are caller supplied."});
    receipt["linear_backend"] = json!(backend);
    receipt["constitutive_model"] = json!(case.model());
    if let Some(a) = &case.active_fiber_stress {
        receipt["active_fiber_stress"] = json!(a);
    }
    if let Some(f) = &fibers {
        receipt["fiber_binding"] = f.binding.clone();
    }
    receipt["physics"] = json!(case.physics());
    if let Some(d) = &case.dynamics {
        receipt["dynamics"] = json!(d);
        receipt["time_units"] = json!("s");
        receipt["spectral_radius_of_infinite_time_step"] = json!(0.5);
        receipt["time_integration"] = json!({"alpha_m":1.,"alpha_f":2./3.,"beta":4./9.,"gamma":5./6.,"native_pressure_clock_delay_seconds":d.time_step_seconds/3.,"pressure_sampling":"physical pressure evaluated at the generalized-alpha force stage; native endpoint clock is shifted in generated ramp files","initial_state":"zero displacement, velocity and acceleration in the caller-asserted stress-free reference"});
    }
    receipt["case_schema"] = json!(case.schema);
    receipt["solid_face_complex"] = json!(case.schema == FACE_COMPLEX_SCHEMA);
    receipt["boundary_edge_statistics"] = boundary_edge_statistics(mesh);
    receipt["resource_profile"] = json!(profile);
    receipt["limits"]["cpu_seconds"] = json!(cpu_seconds);
    receipt["limits"]["wall_seconds"] = json!(wall_seconds);
    receipt["gpu_numerical_execution_verified"] = json!(false);
    receipt["petsc"] = json!(petsc_context);
    if backend != "fsils" {
        receipt["linear_profile"] = json!(if backend == "petsc-ilu" {
            "gmres-ilu1-v1"
        } else {
            "gmres-gamg-v1"
        });
        receipt["petsc_options_sha256"] = json!(digest(petsc_options.as_bytes()));
    }
    receipt["parent_death_signal"] = json!("SIGKILL with post-setpriv parent identity guard");
    save(&output, &receipt)?;
    let result = (|| -> Result<Value> {
        let log = private_file(&output.join("solver.log"))?;
        let err = log.try_clone()?;
        if cancel_file.as_ref().is_some_and(|p| p.exists()) {
            return Err("native solid cancelled before launch".into());
        }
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
            .arg(format!("--cpu={cpu_seconds}"))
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
            .env("LD_LIBRARY_PATH", library_path)
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(err));
        if let Some(home) = env::var_os("HOME") {
            command.env("HOME", home);
        }
        if backend != "fsils" {
            command.env("PETSC_OPTIONS", "-options_file petsc-options.inp");
        }
        let mut child = command.spawn()?;
        let start = Instant::now();
        let status = loop {
            if let Some(s) = child.try_wait()? {
                break s;
            }
            if start.elapsed() >= Duration::from_secs(wall_seconds) {
                let _ = child.kill();
                let _ = child.wait();
                return Err("native solid exceeded wall-time limit".into());
            }
            if cancel_file.as_ref().is_some_and(|p| p.exists()) {
                let _ = child.kill();
                let _ = child.wait();
                return Err("native solid cancelled".into());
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
        receipt["solver_log_sha256"] = json!(digest(&bounded_file(
            &output.join("solver.log"),
            MAX_OUTPUT
        )?));
        if !status.success() {
            return Err("native solver failed; inspect solver.log".into());
        }
        let log = bounded_file(&output.join("solver.log"), MAX_OUTPUT)?;
        for line in String::from_utf8_lossy(&log)
            .lines()
            .filter(|line| line.contains("WARNING"))
        {
            if backend == "fsils"
                || !matches!(
                    line.trim(),
                    "WARNING <PETSC_CREATE_LINEARSOLVER>: precondition the linear system with RCS first."
                        | "WARNING <PETSC_CREATE_LINEARSOLVER>: This will NOT be overwritten by petsc_option.inp!"
                )
            {
                return Err(
                    "native linear solver reported a warning; execution is not accepted".into(),
                );
            }
        }
        for (p, b) in &inputs {
            if bounded_file(&work.join(p), MESH_BYTES)? != b.as_bytes() {
                return Err("native solver changed an input".into());
            }
        }
        if let Some(d) = &case.dynamics {
            // Known PETSc startup notices were checked above. Every numerical
            // step must converge, including steps without a saved VTU.
            let clean = String::from_utf8_lossy(&log)
                .lines()
                .filter(|l| !l.contains("WARNING"))
                .collect::<Vec<_>>()
                .join("\n");
            let status = svmp_activation::structural_status_with_output(
                &clean,
                d.number_of_steps as usize,
                32,
                d.nonlinear_relative_tolerance,
                d.output_interval_steps as usize,
            )?;
            let accepted = status["status"] == "converged";
            receipt["nonlinear_stopping"] = status;
            if !accepted {
                return Err("one or more transient native steps failed nonlinear stopping".into());
            }
        }
        let mut results = Vec::new();
        let mut final_values = Vec::new();
        for step in case.saved_steps() {
            let file = format!("native/1-procs/result_{step:03}.vtu");
            let bytes = bounded_file(&output.join(&file), MESH_BYTES)?;
            let mut fields = vec![PointArrayRequest {
                name: "Displacement",
                components: 3,
            }];
            if case.dynamics.is_some() {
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
            let decoded = decode_mesh(&bytes, &fields)?;
            let positions = decoded.positions_source_units();
            if positions.len() != mesh.vertices_m().len()
                || decoded.cells() != native_cell_order(mesh)
                || positions.iter().zip(mesh.vertices_m()).any(|(p, q)| {
                    // The pinned upstream writer uses vtkPoints' Float32
                    // default. Admit only exact source coordinates or their
                    // exact f32 conversion, never a proximity-based match.
                    *p != [q.x, q.y, q.z]
                        && *p
                            != [
                                f64::from(q.x as f32),
                                f64::from(q.y as f32),
                                f64::from(q.z as f32),
                            ]
                })
            {
                return Err("native result changed coordinates or connectivity/order".into());
            }
            let values = decoded.point_arrays()[0].values();
            let max = values
                .chunks_exact(3)
                .map(|v| v[0].hypot(v[1]).hypot(v[2]))
                .fold(0.0_f64, f64::max);
            let mut result = if let Some(d) = &case.dynamics {
                d.frame(
                    mesh,
                    [
                        values,
                        decoded.point_arrays()[1].values(),
                        decoded.point_arrays()[2].values(),
                    ],
                    step,
                    decoded.time_value_source_units(),
                )?
            } else {
                json!({"maximum_displacement_m":max})
            };
            result["file"] = json!(file);
            if let Some(a) = &case.active_fiber_stress {
                result["prescribed_fiber_second_piola_coefficient_pa"] = json!(
                    a.coefficient(
                        result["time_seconds"]
                            .as_f64()
                            .ok_or("active frame time missing")?
                    )
                );
            }
            result["sha256"] = json!(digest(&bytes));
            result["bytes"] = json!(bytes.len());
            results.push(result);
            if step == case.dynamics.as_ref().map_or(2, |d| d.number_of_steps) {
                final_values = values.to_vec();
            }
        }
        let mut data = json!({"schema":"heart-solid-displacement-v1","coordinate_units":"m","displacement_units":"m","positions":mesh.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"displacement":final_values.chunks_exact(3).collect::<Vec<_>>(),"boundary_faces":mesh.boundary_faces().iter().map(BoundaryFace::vertices).collect::<Vec<_>>(),"tetrahedra":mesh.cells().len(),"young_modulus_pa":case.young_modulus_pa,"poisson_ratio":case.poisson_ratio,"solver_sha256":solver_hash});
        data["case_schema"] = json!(case.schema);
        data["physics"] = json!(case.physics());
        data["constitutive_model"] = json!(case.model());
        if let Some(a) = &case.active_fiber_stress {
            data["active_fiber_stress"] = json!(a);
        }
        if let Some(f) = &fibers {
            data["fiber_binding"] = f.binding.clone();
        }
        data["solid_face_complex"] = json!(case.schema == FACE_COMPLEX_SCHEMA);
        data["boundary_edge_statistics"] = boundary_edge_statistics(mesh);
        if let Some(d) = &case.dynamics {
            data["dynamics"] = json!(d);
            data["time_units"] = json!("s");
            data["frames"] = json!(results);
            data["frame_field_units"] =
                json!({"Displacement":"m","Velocity":"m/s","Acceleration":"m/s^2"});
            data["frame_fields"] = json!(
                "Frame file names reference retained native VTU artifacts; positions/order match this report. The top-level displacement is the final saved frame."
            );
        }
        write_json(&output.join("displacement.json"), &data)?;
        let encoded = serde_json::to_string(&data)?.replace('<', "\\u003c");
        let mut template = include_str!("solid.html").to_owned();
        if case.model() == ConstitutiveModel::NeoHookeanSt91 {
            template = template.replace("Static linear elastic response computed by svMultiPhysics.", "Static finite-strain neo-Hookean/ST91 response computed by svMultiPhysics.")
                .replace("The model omits inertia, finite strain, fibers, activation and fluid coupling.", "The model omits inertia, fibers, activation and fluid coupling. The supplied geometry is an asserted stress-free reference; that assumption is not inferred from imaging.");
        }
        if case.dynamics.is_some() {
            template = template.replace("Static finite-strain neo-Hookean/ST91 response computed by svMultiPhysics.", "Final saved frame of transient neo-Hookean/ST91 elastodynamics computed by svMultiPhysics; the JSON and native VTUs provide the time sequence.")
                .replace("The model omits inertia, fibers, activation and fluid coupling.", "This transient model includes inertia with caller-supplied density and time controls; it omits fibers, activation and fluid coupling.");
        }
        if case.active_fiber_stress.is_some() {
            template=template.replace("it omits fibers, activation and fluid coupling.","it includes explicit fiber directions and prescribed fiber stress, but no electrical/calcium activation, tissue calibration or fluid coupling.");
        }
        let html = template.replace("__HEART_SOLID_DATA__", &encoded);
        private_file(&output.join("index.html"))?.write_all(html.as_bytes())?;
        receipt["report_sha256"] = json!(digest(html.as_bytes()));
        receipt["displacement_json_sha256"] = json!(digest(&bounded_file(
            &output.join("displacement.json"),
            MESH_BYTES
        )?));
        Ok(json!(results))
    })();
    match result {
        Ok(v) => {
            receipt["status"] = json!("completed_unvalidated");
            receipt["results"] = v;
        }
        Err(e) => {
            receipt["status"] = json!(if cancel_file.as_ref().is_some_and(|p| p.exists()) {
                "cancelled"
            } else {
                "failed"
            });
            receipt["error"] = json!(e.to_string());
        }
    }
    save(&output, &receipt)?;
    if receipt["status"] != "completed_unvalidated" {
        return Err("solid execution failed; inspect execution.json and solver.log".into());
    }
    println!(
        "Native solid results: {}. Physical acceptance not evaluated.",
        output.display()
    );
    Ok(())
}

/// A traction patch with interior vertices. Expected u=(Tx/E,-nu Ty/E,-nu Tz/E).
pub(super) fn demo(args: &[OsString]) -> Result<()> {
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!(
            "Usage: hemo-sim prepare-solid-demo --output NEW_DIRECTORY [--shape cube|cylinder] [--divisions 2|4|8 (also 16 for cylinder)] [--young-modulus-pa NUMBER] [--traction-pa NUMBER (cube) | --pressure-pa NUMBER (cylinder)]\nGenerate an analytical research case: a 1 cm traction cube (default), or a quarter thick cylinder with 5/10 mm inner/outer radii and 5 mm length, plane strain and internal pressure. Defaults: 4 radial divisions, E=100000 Pa, nu=0.3, traction/pressure=100 Pa. Cylinder angular/axial divisions are 4n/n. Synthetic controls, not heart tissue."
        );
        return Ok(());
    }
    let mut opts = HashMap::new();
    let mut iter = args.iter();
    while let Some(k) = iter.next() {
        let k = k.to_str().ok_or("invalid option")?;
        let v = iter.next().ok_or("missing option value")?;
        if ![
            "--output",
            "--divisions",
            "--young-modulus-pa",
            "--traction-pa",
            "--pressure-pa",
            "--shape",
        ]
        .contains(&k)
            || opts.insert(k, v).is_some()
        {
            return Err("unknown or duplicate option".into());
        }
    }
    let n = opts
        .get("--divisions")
        .map(|x| {
            x.to_str()
                .ok_or("invalid divisions")?
                .parse::<usize>()
                .map_err(|_| "invalid divisions")
        })
        .transpose()?
        .unwrap_or(4);
    if ![2, 4, 8, 16].contains(&n) {
        return Err("divisions must be 2, 4, 8 or 16 (cylinder only)".into());
    }
    let number = |key: &str, default: f64| -> Result<f64> {
        Ok(opts
            .get(key)
            .map(|s| {
                s.to_str()
                    .ok_or("invalid number")?
                    .parse::<f64>()
                    .map_err(|_| "invalid number")
            })
            .transpose()?
            .unwrap_or(default))
    };
    let e = number("--young-modulus-pa", 100000.0)?;
    let shape = opts
        .get("--shape")
        .map(|s| s.to_str().ok_or("invalid shape"))
        .transpose()?
        .unwrap_or("cube");
    if (shape == "cube" && n == 16)
        || !["cube", "cylinder"].contains(&shape)
        || (shape == "cube" && opts.contains_key("--pressure-pa"))
        || (shape == "cylinder" && opts.contains_key("--traction-pa"))
    {
        return Err(
            "shape must be cube (traction) or cylinder (pressure); see prepare-solid-demo --help"
                .into(),
        );
    }
    if shape == "cylinder" {
        let pressure = number("--pressure-pa", 100.0)?;
        let (mesh, value, analytical) = super::svmp_solid_cylinder::case(n, e, pressure, limits())?;
        return save_prepared(
            Path::new(opts.get("--output").ok_or("--output required")?),
            &mesh,
            &value,
            &analytical,
        );
    }
    let t = number("--traction-pa", 100.0)?;
    let index = |i: usize, j: usize, k: usize| ((k * (n + 1) + j) * (n + 1) + i) as u32;
    let mut points = Vec::new();
    for k in 0..=n {
        for j in 0..=n {
            for i in 0..=n {
                points.push(hemo_geom::Point3::new(
                    i as f64 * 0.01 / n as f64,
                    j as f64 * 0.01 / n as f64,
                    k as f64 * 0.01 / n as f64,
                ));
            }
        }
    }
    let mut cells = Vec::new();
    for k in 0..n {
        for j in 0..n {
            for i in 0..n {
                let a = index(i, j, k);
                let b = index(i + 1, j, k);
                let c = index(i + 1, j + 1, k);
                let d = index(i, j + 1, k);
                let e = index(i, j, k + 1);
                let f = index(i + 1, j, k + 1);
                let g = index(i + 1, j + 1, k + 1);
                let h = index(i, j + 1, k + 1);
                cells.extend([
                    [a, b, c, g],
                    [a, c, d, g],
                    [a, d, h, g],
                    [a, h, e, g],
                    [a, e, f, g],
                    [a, f, b, g],
                ]);
            }
        }
    }
    let mesh = TetrahedralMesh::new(points, cells, limits(), || false)?;
    let mut boundaries = Vec::new();
    for axis in 0..3 {
        let faces: Vec<_> = mesh
            .boundary_faces()
            .iter()
            .filter(|f| {
                f.vertices().iter().all(|&v| {
                    let p = mesh.vertices_m()[v as usize];
                    [p.x, p.y, p.z][axis] == 0.0
                })
            })
            .map(BoundaryFace::vertices)
            .collect();
        let mut directions = [false; 3];
        directions[axis] = true;
        boundaries.push(json!({"faces":faces,"type":"zero_displacement","directions":directions}));
    }
    let faces: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .filter(|f| {
            f.vertices()
                .iter()
                .all(|&v| mesh.vertices_m()[v as usize].x == 0.01)
        })
        .map(BoundaryFace::vertices)
        .collect();
    boundaries.push(json!({"faces":faces,"type":"normal_traction","outward_pa":t}));
    let value = json!({"schema":"heart-native-solid-case-v1","mesh":"mesh.vtu","coordinate_units":"m","young_modulus_pa":e,"poisson_ratio":0.3,"boundaries":boundaries});
    let output = Path::new(opts.get("--output").ok_or("--output required")?);
    let analytical = json!({"schema":"heart-solid-traction-analytical-v1","length_m":0.01,"young_modulus_pa":e,"poisson_ratio":0.3,"outward_traction_pa":t,"displacement":"[T*x/E, -nu*T*y/E, -nu*T*z/E]","stress_pa":[t,0,0,0,0,0],"strain_energy_j":0.5*t*t/e*1e-6,"divisions":n,"scope":"affine static patch; not spatial convergence order, dynamics, heart tissue or clinical validation"});
    save_prepared(output, &mesh, &value, &analytical)
}

fn save_prepared(
    output: &Path,
    mesh: &TetrahedralMesh,
    value: &Value,
    analytical: &Value,
) -> Result<()> {
    let case: Case = serde_json::from_value(value.clone())?;
    admit(&case, mesh)?;
    private_dir(output)?;
    private_file(&output.join("mesh.vtu"))?.write_all(mesh_xml(mesh).as_bytes())?;
    write_json(&output.join("case.json"), value)?;
    write_json(&output.join("analytical.json"), analytical)?;
    println!(
        "Prepared native solid analytical case: {}",
        output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn finite_strain_requires_explicit_schema_and_follower_pressure() {
        let mesh = decode_mesh(
            include_bytes!("../../../examples/native-solid/mesh.vtu"),
            &[],
        )
        .unwrap()
        .into_si(1., limits(), || false)
        .unwrap()
        .mesh;
        let mut value: Value =
            serde_json::from_slice(include_bytes!("../../../examples/native-solid/case.json"))
                .unwrap();
        assert!(admit_case_bytes(&serde_json::to_vec(&value).unwrap(), &mesh).is_ok());
        value["schema"] = json!(NEO_HOOKEAN_SCHEMA);
        assert!(admit_case_bytes(&serde_json::to_vec(&value).unwrap(), &mesh).is_err());
        for group in value["boundaries"].as_array_mut().unwrap() {
            if group["type"] == "normal_traction" {
                let pressure = -group["outward_pa"].as_f64().unwrap();
                group.as_object_mut().unwrap().remove("outward_pa");
                group["type"] = json!("follower_pressure");
                group["pressure_pa"] = json!(pressure);
            }
        }
        assert!(admit_case_bytes(&serde_json::to_vec(&value).unwrap(), &mesh).is_ok());
        let case: Case = serde_json::from_value(value.clone()).unwrap();
        let xml = solver_xml(&case);
        assert!(xml.contains("<Add_equation type=\"struct\">"));
        assert!(xml.contains("<Constitutive_model type=\"neoHookean\">"));
        assert!(xml.contains("<Dilational_penalty_model>ST91</Dilational_penalty_model>"));
        assert!(xml.contains("<Follower_pressure_load>true</Follower_pressure_load>"));
        value["schema"] = json!("heart-native-solid-case-v1");
        assert!(admit_case_bytes(&serde_json::to_vec(&value).unwrap(), &mesh).is_err());
    }

    #[test]
    fn edge_attachment_does_not_supply_missing_body_constraints() {
        let p = vec![
            hemo_geom::Point3::new(0., 0., 0.),
            hemo_geom::Point3::new(1., 0., 0.),
            hemo_geom::Point3::new(0., 1., 0.),
            hemo_geom::Point3::new(0., 0., 1.),
            hemo_geom::Point3::new(0., -1., 0.),
            hemo_geom::Point3::new(0., 0., -1.),
        ];
        let mesh = TetrahedralMesh::new_solid_face_complex(
            p,
            vec![[0, 1, 2, 3], [0, 1, 4, 5]],
            limits(),
            || false,
        )
        .unwrap();
        let mut value = json!({"schema":FACE_COMPLEX_SCHEMA,"mesh":"mesh.vtu","coordinate_units":"m","young_modulus_pa":100000.,"poisson_ratio":0.3,"boundaries":[{"type":"zero_displacement","directions":[true,true,true],"faces":[[0,2,3]]},{"type":"normal_traction","outward_pa":1.,"faces":[[1,2,3]]}]});
        let err = admit(&serde_json::from_value(value.clone()).unwrap(), &mesh).unwrap_err();
        assert!(err.to_string().contains("face-connected body"));
        value["boundaries"].as_array_mut().unwrap().push(
            json!({"type":"zero_displacement","directions":[true,true,true],"faces":[[0,4,5]]}),
        );
        admit(&serde_json::from_value(value).unwrap(), &mesh).unwrap();
        let stats = boundary_edge_statistics(&mesh);
        assert_eq!(stats["edges_without_two_boundary_faces"], 1);
        assert_eq!(stats["maximum_boundary_faces_per_edge"], 4);
    }

    fn fixture() -> (tempfile::TempDir, PathBuf, Value, TetrahedralMesh) {
        let root = tempfile::tempdir().unwrap();
        let dir = root.path().join("case");
        demo(&[
            "--output".into(),
            dir.as_os_str().into(),
            "--divisions".into(),
            "2".into(),
        ])
        .unwrap();
        let value: Value =
            serde_json::from_slice(&fs::read(dir.join("case.json")).unwrap()).unwrap();
        let mesh = decode_mesh(&fs::read(dir.join("mesh.vtu")).unwrap(), &[])
            .unwrap()
            .into_si(1.0, limits(), || false)
            .unwrap()
            .mesh;
        (root, dir, value, mesh)
    }

    #[test]
    fn explicit_faces_remove_rigid_modes_and_keep_interior_vertices() {
        let (_root, _dir, value, mesh) = fixture();
        let case: Case = serde_json::from_value(value.clone()).unwrap();
        assert_eq!(mesh.vertices_m().len(), 27);
        assert_eq!(mesh.cells().len(), 48);
        assert_eq!(admit(&case, &mesh).unwrap().len(), 4);
        let mut underconstrained = value;
        underconstrained["boundaries"]
            .as_array_mut()
            .unwrap()
            .remove(1);
        let case: Case = serde_json::from_value(underconstrained).unwrap();
        assert!(
            admit(&case, &mesh)
                .unwrap_err()
                .to_string()
                .contains("rigid modes")
        );
    }

    #[test]
    fn cylinder_has_pressure_faces_and_plane_strain_constraints() {
        let root = tempfile::tempdir().unwrap();
        let output = root.path().join("cylinder");
        demo(&[
            "--shape".into(),
            "cylinder".into(),
            "--divisions".into(),
            "2".into(),
            "--output".into(),
            output.as_os_str().into(),
        ])
        .unwrap();
        let value: Value =
            serde_json::from_slice(&fs::read(output.join("case.json")).unwrap()).unwrap();
        let mesh = decode_mesh(&fs::read(output.join("mesh.vtu")).unwrap(), &[])
            .unwrap()
            .into_si(1.0, limits(), || false)
            .unwrap()
            .mesh;
        let groups = admit(&serde_json::from_value(value.clone()).unwrap(), &mesh).unwrap();
        assert_eq!(mesh.vertices_m().len(), 81);
        assert_eq!(mesh.cells().len(), 192);
        assert_eq!(
            groups.iter().map(Vec::len).collect::<Vec<_>>(),
            vec![8, 8, 32, 32, 32]
        );
        assert_eq!(value["boundaries"][4]["outward_pa"], -100.0);
        for f in &groups[4] {
            let p = mesh.vertices_m()[f.vertices()[0] as usize];
            let normal = f.outward_normal();
            assert!(p.x * normal[0] + p.y * normal[1] < 0.0);
        }
        let area_volume: f64 = mesh.cell_geometry().iter().map(|g| g.volume_m3()).sum();
        let expected = 8.0 * (std::f64::consts::PI / 16.0).sin() / 2.0
            * (0.01_f64.powi(2) - 0.005_f64.powi(2))
            * 0.005;
        assert!((area_volume - expected).abs() < 1e-18);
        assert!(
            demo(&[
                "--shape".into(),
                "cylinder".into(),
                "--traction-pa".into(),
                "100".into(),
                "--output".into(),
                root.path().join("bad").into_os_string()
            ])
            .is_err()
        );
        assert!(!root.path().join("bad").exists());
    }

    #[test]
    fn rejects_unknown_boundary_options_and_invalid_material_units() {
        let (_root, _dir, mut value, mesh) = fixture();
        value["boundaries"][0]["ignored_misspelling"] = json!(true);
        assert!(serde_json::from_value::<Case>(value.clone()).is_err());
        value["boundaries"][0]
            .as_object_mut()
            .unwrap()
            .remove("ignored_misspelling");
        value["coordinate_units"] = json!("mm");
        assert!(admit(&serde_json::from_value(value.clone()).unwrap(), &mesh).is_err());
        value["coordinate_units"] = json!("m");
        value["poisson_ratio"] = json!(0.5);
        assert!(admit(&serde_json::from_value(value).unwrap(), &mesh).is_err());
    }

    #[test]
    fn rejects_duplicate_and_interior_faces() {
        let (_root, _dir, mut value, mesh) = fixture();
        value["boundaries"][3]["faces"][0] = value["boundaries"][0]["faces"][0].clone();
        assert!(
            admit(&serde_json::from_value(value.clone()).unwrap(), &mesh)
                .unwrap_err()
                .to_string()
                .contains("more than once")
        );
        value["boundaries"][3]["faces"][0] = json!([0, 1, 26]);
        assert!(
            admit(&serde_json::from_value(value).unwrap(), &mesh)
                .unwrap_err()
                .to_string()
                .contains("not a volume boundary")
        );
    }

    #[test]
    fn rejects_unconstrained_disconnected_solid() {
        let (_root, _dir, value, mesh) = fixture();
        let mut vertices = mesh.vertices_m().to_vec();
        vertices.extend(
            mesh.vertices_m()
                .iter()
                .map(|p| hemo_geom::Point3::new(p.x + 0.02, p.y, p.z)),
        );
        let mut cells = mesh.cells().to_vec();
        cells.extend(mesh.cells().iter().map(|c| c.map(|v| v + 27)));
        let disconnected = TetrahedralMesh::new(vertices, cells, limits(), || false).unwrap();
        assert!(
            admit(
                &serde_json::from_value(value.clone()).unwrap(),
                &disconnected
            )
            .unwrap_err()
            .to_string()
            .contains("each connected component")
        );
        let mut both = value.clone();
        let mut second = value["boundaries"].as_array().unwrap().clone();
        for group in &mut second {
            for face in group["faces"].as_array_mut().unwrap() {
                for v in face.as_array_mut().unwrap() {
                    *v = json!(v.as_u64().unwrap() + 27);
                }
            }
        }
        both["boundaries"].as_array_mut().unwrap().extend(second);
        assert_eq!(
            admit(&serde_json::from_value(both).unwrap(), &disconnected)
                .unwrap()
                .len(),
            8
        );
    }

    #[test]
    #[cfg(target_os = "linux")]
    fn zero_exit_without_fields_fails_and_existing_output_is_preserved() {
        let (root, dir, _value, _mesh) = fixture();
        let output = root.path().join("run");
        let args = vec![
            "--solver".into(),
            "/usr/bin/true".into(),
            "--case".into(),
            dir.join("case.json").into_os_string(),
            "--runtime-prefix".into(),
            root.path().as_os_str().into(),
            "--library-dir".into(),
            root.path().as_os_str().into(),
            "--output".into(),
            output.as_os_str().into(),
        ];
        assert!(run(&args).is_err());
        let before = fs::read(output.join("execution.json")).unwrap();
        let receipt: Value = serde_json::from_slice(&before).unwrap();
        assert_eq!(receipt["status"], "failed");
        assert_eq!(receipt["exit_code"], 0);
        assert!(!output.join("index.html").exists());
        assert!(run(&args).is_err());
        assert_eq!(fs::read(output.join("execution.json")).unwrap(), before);
    }
}
