//! Geometry-linked preparation for the existing native static solid adapter.
//! Plane selectors are caller declarations, never inferred anatomical names.
use super::anatomy_boundary::{AnatomyLink, link};
use super::*;
use hemo_geom::{HalfEdgeMesh, volume::TetrahedralMesh};
use hemo_io::{BufferMeshParser, GeometryUnits, Limits, MeshFormat, MeshParser, ParseOptions};

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Setup {
    schema: String,
    coordinate_units: String,
    young_modulus_pa: f64,
    poisson_ratio: f64,
    #[serde(default)]
    constitutive_model: svmp_solid::ConstitutiveModel,
    #[serde(default)]
    dynamics: Option<svmp_solid_transient::Dynamics>,
    #[serde(default)]
    active_fiber_stress: Option<svmp_solid_active::ActiveFiberStress>,
    acknowledge_research_only: bool,
    assumptions: Vec<String>,
    boundaries: Vec<Group>,
}
#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Group {
    selection: Selection,
    condition: Condition,
}
#[derive(serde::Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum Selection {
    Plane {
        origin_m: [f64; 3],
        normal: [f64; 3],
        tolerance_m: f64,
    },
    Faces {
        faces: Vec<[u32; 3]>,
    },
    SurfaceInterface {
        adjacent_label: i64,
    },
    Remaining,
}
#[derive(serde::Deserialize)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
enum Condition {
    ZeroDisplacement { directions: [bool; 3] },
    NormalTraction { outward_pa: f64 },
    FollowerPressure { pressure_pa: f64 },
}
fn face_key(mut v: [u32; 3]) -> [u32; 3] {
    v.sort_unstable();
    v
}
fn interface_faces(
    report: &Value,
    link: &AnatomyLink,
    adjacent_label: i64,
) -> Result<Vec<[u32; 3]>> {
    let metadata = &report["surface_interfaces"];
    if metadata["schema"] != "heart-labelmap-surface-interfaces-v1"
        || metadata["triangle_order"] != "surface.vtp Polys order; triangles only"
        || metadata["triangle_range_format"] != "zero-based half-open [start,end)"
        || metadata["selected_label"] != report["label"]
        || metadata["selected_label"].as_i64() == Some(adjacent_label)
    {
        return Err("matching explicit label-interface provenance required".into());
    }
    let mut seen = HashSet::new();
    let mut labels = HashSet::new();
    let mut result = Vec::new();
    let groups = metadata["groups"]
        .as_array()
        .ok_or("invalid label-interface groups")?;
    let ranges = |value: &Value| -> Result<Vec<usize>> {
        let ranges = value
            .as_array()
            .ok_or("invalid interface triangle ranges")?;
        let mut ids = Vec::new();
        for range in ranges {
            let pair = range
                .as_array()
                .filter(|v| v.len() == 2)
                .ok_or("invalid triangle range")?;
            let start = usize::try_from(pair[0].as_u64().ok_or("invalid triangle range start")?)?;
            let end = usize::try_from(pair[1].as_u64().ok_or("invalid triangle range end")?)?;
            if start >= end
                || end > link.ordered_surface_faces.len()
                || ids.len().saturating_add(end - start) > link.ordered_surface_faces.len()
            {
                return Err("interface triangle range exceeds surface".into());
            }
            ids.extend(start..end);
        }
        Ok(ids)
    };
    for group in groups {
        let region = group["adjacent_label"]
            .as_i64()
            .ok_or("invalid adjacent region label")?;
        if !labels.insert(region) || metadata["selected_label"].as_i64() == Some(region) {
            return Err("duplicate or selected adjacent region label".into());
        }
        let ids = ranges(&group["triangle_ranges"])?;
        if ids.is_empty() || group["triangles"].as_u64() != Some(ids.len() as u64) {
            return Err("inconsistent interface triangle count".into());
        }
        for id in ids {
            if id >= link.ordered_surface_faces.len() || !seen.insert(id) {
                return Err("duplicate or invalid interface triangle".into());
            }
            if region == adjacent_label {
                result.extend_from_slice(&link.ordered_surface_faces[id]);
            }
        }
    }
    let unknown = ranges(&metadata["unclassified_triangle_ranges"])?;
    if metadata["unclassified_triangles"].as_u64() != Some(unknown.len() as u64) {
        return Err("inconsistent unclassified triangle count".into());
    }
    for id in unknown {
        if id >= link.ordered_surface_faces.len() || !seen.insert(id) {
            return Err("duplicate or invalid unclassified triangle".into());
        }
    }
    if seen.len() != link.ordered_surface_faces.len() {
        return Err("interface provenance does not partition the exact surface".into());
    }
    if result.is_empty() {
        return Err("selected label interface is absent or entirely unclassified".into());
    }
    Ok(result)
}
pub(super) fn match_mesh(surface: &HalfEdgeMesh, mesh: &TetrahedralMesh) -> Result<Value> {
    Ok(link(surface, mesh)?.receipt)
}

pub(super) fn read_surface(
    report_bytes: &[u8],
    surface_bytes: &[u8],
) -> Result<(Value, HalfEdgeMesh)> {
    if report_bytes.len() > 1_000_000 {
        return Err("anatomy surface input byte limit".into());
    }
    let report = serde_json::from_slice::<Unique>(report_bytes)?.0;
    if report["schema"] != "heart-imported-labelmap-result-v1"
        || report["coordinate_frame"] != "DICOM BIPED LPS; metres"
        || report["surface"]["sha256"] != digest(surface_bytes)
        || report["surface"]["closed"] != true
    {
        return Err("anatomy report and closed metre surface do not match".into());
    }
    let surface = HalfEdgeMesh::new(BufferMeshParser.parse(
        MeshFormat::Vtp,
        surface_bytes,
        ParseOptions {
            units: GeometryUnits::Metres,
            limits: Limits {
                input_bytes: surface_bytes.len(),
                decoded_bytes: usize::MAX,
                vertices: usize::MAX,
                triangles: usize::MAX,
                ..Limits::default()
            },
        },
    )?)?;
    if !surface.is_closed() || surface.signed_volume_m3()? <= 0.0 {
        return Err("positive-volume closed anatomy surface required".into());
    }
    Ok((report, surface))
}

fn prepare(
    report_bytes: &[u8],
    surface_bytes: &[u8],
    mesh_bytes: &[u8],
    setup_bytes: &[u8],
) -> Result<(Value, Value)> {
    if report_bytes.len() > 1_000_000
        || mesh_bytes.len() > 100_000_000
        || setup_bytes.len() > 16_000_000
    {
        return Err("anatomy preparation input byte limit".into());
    }
    let (report, surface) = read_surface(report_bytes, surface_bytes)?;
    let setup: Setup = serde_json::from_value(serde_json::from_slice::<Unique>(setup_bytes)?.0)?;
    if setup.schema != "heart-anatomy-solid-setup-v1"
        || setup.coordinate_units != "m"
        || !setup.acknowledge_research_only
        || setup.assumptions.is_empty()
        || setup.assumptions.len() > 16
        || setup
            .assumptions
            .iter()
            .any(|s| s.is_empty() || s.len() > 512)
        || setup.boundaries.is_empty()
        || setup.boundaries.len() > 64
    {
        return Err(
            "explicit research acknowledgment, assumptions and bounded setup required".into(),
        );
    }
    let imported =
        svmp_solid::decode_mesh(mesh_bytes, &[])?.into_si(1., svmp_solid::limits(), || false)?;
    let mesh = &imported.mesh;
    let linked = link(&surface, mesh)?;
    let mut assigned = HashSet::new();
    let mut boundaries = Vec::new();
    let mut selections = Vec::new();
    for group in setup.boundaries {
        let faces: Vec<[u32; 3]> = match &group.selection {
            Selection::SurfaceInterface { adjacent_label } => {
                interface_faces(&report, &linked, *adjacent_label)?
            }
            Selection::Remaining => mesh
                .boundary_faces()
                .iter()
                .filter(|f| !assigned.contains(&face_key(f.vertices())))
                .map(|f| f.vertices())
                .collect(),
            Selection::Faces { faces } => {
                if faces.len() > mesh.boundary_faces().len() {
                    return Err("explicit boundary face count limit".into());
                }
                faces.clone()
            }
            Selection::Plane {
                origin_m,
                normal,
                tolerance_m,
            } => {
                let norm = normal[0].hypot(normal[1]).hypot(normal[2]);
                if origin_m.iter().chain(normal).any(|v| !v.is_finite())
                    || !norm.is_finite()
                    || norm <= 0.
                    || !tolerance_m.is_finite()
                    || *tolerance_m <= 0.
                    || *tolerance_m > 1e-5
                {
                    return Err("finite plane and tolerance in (0,1e-5]m required".into());
                }
                let n = normal.map(|v| v / norm);
                mesh.boundary_faces()
                    .iter()
                    .filter(|f| {
                        f.vertices().iter().all(|&v| {
                            let p = mesh.vertices_m()[v as usize];
                            ((p.x - origin_m[0]) * n[0]
                                + (p.y - origin_m[1]) * n[1]
                                + (p.z - origin_m[2]) * n[2])
                                .abs()
                                <= *tolerance_m
                        })
                    })
                    .map(|f| f.vertices())
                    .collect()
            }
        };
        if faces.is_empty() {
            return Err("boundary selection is empty".into());
        }
        for face in &faces {
            if !assigned.insert(face_key(*face)) {
                return Err("boundary selections overlap".into());
            }
        }
        selections.push(json!({"faces":faces.len(),"selector":match group.selection{Selection::Plane{origin_m,normal,tolerance_m}=>json!({"type":"plane","origin_m":origin_m,"normal":normal,"tolerance_m":tolerance_m}),Selection::Faces{..}=>json!({"type":"explicit_faces"}),Selection::SurfaceInterface{adjacent_label}=>json!({"type":"surface_interface","adjacent_label":adjacent_label}),Selection::Remaining=>json!({"type":"remaining"})}}));
        boundaries.push(match group.condition {
            Condition::ZeroDisplacement { directions } => {
                json!({"type":"zero_displacement","directions":directions,"faces":faces})
            }
            Condition::NormalTraction { outward_pa } => {
                json!({"type":"normal_traction","outward_pa":outward_pa,"faces":faces})
            }
            Condition::FollowerPressure { pressure_pa } => {
                json!({"type":"follower_pressure","pressure_pa":pressure_pa,"faces":faces})
            }
        });
    }
    let mut case = json!({"schema":setup.constitutive_model.schema(),"mesh":"mesh.vtu","coordinate_units":"m","young_modulus_pa":setup.young_modulus_pa,"poisson_ratio":setup.poisson_ratio,"boundaries":boundaries});
    if let Some(d) = &setup.dynamics {
        if setup.constitutive_model != svmp_solid::ConstitutiveModel::NeoHookeanSt91 {
            return Err(
                "inertial dynamics currently requires explicit neo_hookean_st91 material".into(),
            );
        }
        d.validate()?;
        case["schema"] = json!(svmp_solid_transient::SCHEMA);
        case["dynamics"] = json!(d);
    }
    if let Some(a) = &setup.active_fiber_stress {
        if setup.dynamics.is_none() {
            return Err(
                "active fiber stress requires explicit transient neo-Hookean dynamics".into(),
            );
        }
        case["schema"] = json!(svmp_solid_active::SCHEMA);
        case["active_fiber_stress"] = json!(a);
    }
    svmp_solid::admit_case_bytes(&serde_json::to_vec(&case)?, mesh)?;
    let mut preparation = json!({"schema":"heart-anatomy-solid-preparation-v1","physics":setup.constitutive_model.physics(),"status":"prepared_unvalidated","coordinate_units":"m","anatomy_report_sha256":digest(report_bytes),"surface_sha256":digest(surface_bytes),"mesh_sha256":digest(mesh_bytes),"setup_sha256":digest(setup_bytes),"anatomy_context":report,"assumptions_caller_asserted":setup.assumptions,"boundary_selections":selections,"mesh":{"vertices":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"boundary_faces":mesh.boundary_faces().len()},"anatomy_mesh_link":linked.receipt,"clinical_validation":false});
    if let Some(d) = &setup.dynamics {
        preparation["physics"] = json!(svmp_solid_transient::PHYSICS);
        preparation["dynamics"] = json!(d);
    }
    if let Some(a) = &setup.active_fiber_stress {
        let field = a.field(mesh_bytes, mesh.cells().len())?;
        preparation["physics"] = json!(svmp_solid_active::PHYSICS);
        preparation["active_fiber_stress"] = json!(a);
        preparation["fiber_binding"] = field.binding;
    }
    Ok((case, preparation))
}
pub(super) fn run(args: &[std::ffi::OsString]) -> Result<()> {
    if args.len() == 1 && args[0] == "--help" {
        println!(
            "Usage: hemo-sim prepare-anatomy-solid --anatomy-report anatomy.json --surface surface.vtp --mesh TETRAHEDRAL.vtu --setup SETUP.json --output NEW_DIRECTORY\nVerify exact anatomy boundary correspondence and prepare the existing native static-solid case. Explicit SI material, loads, selectors and research assumptions required. Optional constitutive_model=neo_hookean_st91 selects finite strain with explicit follower_pressure. Optional dynamics declares reference density, physical time step/count, saved-frame cadence and pressure-ramp duration; all are caller assumptions. Optional active_fiber_stress adds a prescribed contractile fiber-stress ramp or raised-cosine cycle with explicit uniform_lps or mesh_cell_data_lps directions; active stress requires neo-Hookean dynamics. Omitted options preserve existing defaults. No automatic meshing or anatomical review; no clinical acceptance."
        );
        return Ok(());
    }
    let mut options = HashMap::new();
    let mut it = args.iter();
    while let Some(k) = it.next() {
        let k = k.to_str().ok_or("invalid option")?;
        let v = it.next().ok_or("missing value")?;
        if ![
            "--anatomy-report",
            "--surface",
            "--mesh",
            "--setup",
            "--output",
        ]
        .contains(&k)
            || options.insert(k, v).is_some()
        {
            return Err("unknown or duplicate option".into());
        }
    }
    if options.len() != 5 {
        return Err("see prepare-anatomy-solid --help".into());
    }
    let report = bounded_file(Path::new(options["--anatomy-report"]), 1_000_000)?;
    let surface = bounded_file(Path::new(options["--surface"]), u64::MAX)?;
    let mesh = bounded_file(Path::new(options["--mesh"]), 100_000_000)?;
    let setup = bounded_file(Path::new(options["--setup"]), 16_000_000)?;
    let (case, mut preparation) = prepare(&report, &surface, &mesh, &setup)?;
    let output = Path::new(options["--output"]);
    private_dir(output)?;
    for (name, bytes) in [
        ("anatomy.json", report.as_slice()),
        ("source-surface.vtp", surface.as_slice()),
        ("mesh.vtu", mesh.as_slice()),
        ("setup.json", setup.as_slice()),
    ] {
        private_file(&output.join(name))?.write_all(bytes)?;
    }
    write_json(&output.join("case.json"), &case)?;
    preparation["case_sha256"] = json!(digest(&bounded_file(
        &output.join("case.json"),
        100_000_000
    )?));
    write_json(&output.join("preparation.json"), &preparation)?;
    println!(
        "Prepared geometry-linked research solid: {}",
        output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_geom::Point3;
    #[test]
    fn interface_pressure_follows_all_verified_facet_descendants() {
        let mut points = vec![
            Point3::new(0., 0., 0.),
            Point3::new(0.01, 0., 0.),
            Point3::new(0., 0.01, 0.),
            Point3::new(0., 0., 0.01),
        ];
        let original = TetrahedralMesh::new(
            points.clone(),
            vec![[0, 1, 2, 3]],
            svmp_solid::limits(),
            || false,
        )
        .unwrap();
        let surface = svmp_solid::face_xml(&original, original.boundary_faces());
        let pressure = original
            .boundary_faces()
            .iter()
            .position(|f| face_key(f.vertices()) == [0, 1, 2])
            .unwrap();
        let exterior: Vec<_> = (0..4)
            .filter(|&i| i != pressure)
            .map(|i| [i, i + 1])
            .collect();
        let report = json!({
            "schema":"heart-imported-labelmap-result-v1",
            "coordinate_frame":"DICOM BIPED LPS; metres", "label":1,
            "surface":{"sha256":digest(surface.as_bytes()),"closed":true},
            "surface_interfaces":{
                "schema":"heart-labelmap-surface-interfaces-v1", "selected_label":1,
                "triangle_order":"surface.vtp Polys order; triangles only",
                "triangle_range_format":"zero-based half-open [start,end)",
                "groups":[
                    {"adjacent_label":0,"triangles":3,"triangle_ranges":exterior},
                    {"adjacent_label":2,"triangles":1,"triangle_ranges":[[pressure,pressure+1]]}
                ],"unclassified_triangles":0,"unclassified_triangle_ranges":[]
            }
        });
        points.push(Point3::new(0.01 / 3., 0.01 / 3., 0.));
        let refined = TetrahedralMesh::new(
            points,
            vec![[0, 1, 4, 3], [1, 2, 4, 3], [2, 0, 4, 3]],
            svmp_solid::limits(),
            || false,
        )
        .unwrap();
        let mut bytes = Vec::new();
        hemo_io::tetgen::write_vtu(&refined, &mut bytes).unwrap();
        let setup = json!({
            "schema":"heart-anatomy-solid-setup-v1", "coordinate_units":"m",
            "young_modulus_pa":100000,"poisson_ratio":0.3,
            "acknowledge_research_only":true,
            "assumptions":["Synthetic subdivided tetrahedron; arbitrary material and unit pressure."],
            "boundaries":[
                {"selection":{"type":"plane","origin_m":[0,0,0],"normal":[1,0,0],"tolerance_m":1e-9},"condition":{"type":"zero_displacement","directions":[true,true,true]}},
                {"selection":{"type":"surface_interface","adjacent_label":2},"condition":{"type":"normal_traction","outward_pa":-1}}
            ]
        });
        let (case, receipt) = prepare(
            &serde_json::to_vec(&report).unwrap(),
            surface.as_bytes(),
            &bytes,
            &serde_json::to_vec(&setup).unwrap(),
        )
        .unwrap();
        assert_eq!(receipt["boundary_selections"][1]["faces"], 3);
        let faces = case["boundaries"][1]["faces"].as_array().unwrap();
        assert_eq!(faces.len(), 3);
        assert!(faces.iter().all(|f| {
            f.as_array()
                .unwrap()
                .iter()
                .all(|v| refined.vertices_m()[v.as_u64().unwrap() as usize].z == 0.)
        }));
    }

    #[test]
    fn exact_boundary_link_and_explicit_model_admission() {
        let bytes = include_bytes!("../../../examples/native-solid/mesh.vtu");
        let imported = svmp_solid::decode_mesh(bytes, &[])
            .unwrap()
            .into_si(1., svmp_solid::limits(), || false)
            .unwrap();
        let mesh = &imported.mesh;
        let surface = svmp_solid::face_xml(mesh, mesh.boundary_faces());
        let report = json!({"schema":"heart-imported-labelmap-result-v1","coordinate_frame":"DICOM BIPED LPS; metres","surface":{"sha256":digest(surface.as_bytes()),"closed":true}});
        let r = serde_json::to_vec(&report).unwrap();
        let setup = json!({"schema":"heart-anatomy-solid-setup-v1","coordinate_units":"m","young_modulus_pa":100000,"poisson_ratio":0.3,"acknowledge_research_only":true,"assumptions":["Synthetic cube; arbitrary material and boundary test"],"boundaries":[{"selection":{"type":"plane","origin_m":[0,0,0],"normal":[1,0,0],"tolerance_m":1e-9},"condition":{"type":"zero_displacement","directions":[true,true,true]}},{"selection":{"type":"remaining"},"condition":{"type":"normal_traction","outward_pa":1}}]});
        let s = serde_json::to_vec(&setup).unwrap();
        let (case, prep) = prepare(&r, surface.as_bytes(), bytes, &s).unwrap();
        assert_eq!(case["mesh"], "mesh.vtu");
        assert_eq!(
            prep["anatomy_mesh_link"]["exact_boundary_facets"],
            mesh.boundary_faces().len()
        );
        let mut bad = setup.clone();
        bad["boundaries"][0]["selection"]["origin_m"] = json!([1, 0, 0]);
        assert!(
            prepare(
                &r,
                surface.as_bytes(),
                bytes,
                &serde_json::to_vec(&bad).unwrap()
            )
            .is_err()
        );
        let mut bad = setup;
        bad["boundaries"][0]["condition"]["directions"] = json!([false, false, false]);
        assert!(
            prepare(
                &r,
                surface.as_bytes(),
                bytes,
                &serde_json::to_vec(&bad).unwrap()
            )
            .is_err()
        );
        let wrong = surface.replace("0.01", "0.011");
        let mut report = report;
        report["surface"]["sha256"] = json!(digest(wrong.as_bytes()));
        assert!(
            prepare(
                &serde_json::to_vec(&report).unwrap(),
                wrong.as_bytes(),
                bytes,
                &s
            )
            .is_err()
        );
    }

    #[test]
    fn surface_region_selection_maps_exact_facets_and_rejects_incomplete_or_overlapping_provenance()
    {
        let bytes = include_bytes!("../../../examples/native-solid/mesh.vtu");
        let imported = svmp_solid::decode_mesh(bytes, &[])
            .unwrap()
            .into_si(1., svmp_solid::limits(), || false)
            .unwrap();
        let mesh = &imported.mesh;
        let surface = svmp_solid::face_xml(mesh, mesh.boundary_faces());
        let parsed = HalfEdgeMesh::new(
            BufferMeshParser
                .parse(
                    MeshFormat::Vtp,
                    surface.as_bytes(),
                    ParseOptions {
                        units: GeometryUnits::Metres,
                        limits: Limits::default(),
                    },
                )
                .unwrap(),
        )
        .unwrap();
        let mut inside = Vec::new();
        let mut exterior = Vec::new();
        for (i, f) in parsed.mesh().triangles().iter().enumerate() {
            if f.iter()
                .all(|&v| (parsed.mesh().vertices()[v as usize].x - 0.01).abs() < 1e-12)
            {
                inside.push(i);
            } else {
                exterior.push(i);
            }
        }
        assert!(!inside.is_empty());
        let ranges = |v: &[usize]| v.iter().map(|&i| [i, i + 1]).collect::<Vec<_>>();
        let report = json!({"schema":"heart-imported-labelmap-result-v1","coordinate_frame":"DICOM BIPED LPS; metres","label":1,"surface":{"sha256":digest(surface.as_bytes()),"closed":true},"surface_interfaces":{"schema":"heart-labelmap-surface-interfaces-v1","selected_label":1,"triangle_order":"surface.vtp Polys order; triangles only","triangle_range_format":"zero-based half-open [start,end)","groups":[{"adjacent_label":0,"triangles":exterior.len(),"triangle_ranges":ranges(&exterior)},{"adjacent_label":2,"triangles":inside.len(),"triangle_ranges":ranges(&inside)}],"unclassified_triangles":0,"unclassified_triangle_ranges":[]}});
        let setup = json!({"schema":"heart-anatomy-solid-setup-v1","coordinate_units":"m","young_modulus_pa":100000,"poisson_ratio":0.3,"acknowledge_research_only":true,"assumptions":["Synthetic cube interface mapping; numeric region 2 is a fixture label."],"boundaries":[{"selection":{"type":"plane","origin_m":[0,0,0],"normal":[1,0,0],"tolerance_m":1e-9},"condition":{"type":"zero_displacement","directions":[true,true,true]}},{"selection":{"type":"surface_interface","adjacent_label":2},"condition":{"type":"normal_traction","outward_pa":-1}}]});
        let prepare_report = |report: &Value, setup: &Value| {
            prepare(
                &serde_json::to_vec(report).unwrap(),
                surface.as_bytes(),
                bytes,
                &serde_json::to_vec(setup).unwrap(),
            )
        };
        let (case, receipt) = prepare_report(&report, &setup).unwrap();
        assert_eq!(receipt["boundary_selections"][1]["faces"], inside.len());
        for f in case["boundaries"][1]["faces"].as_array().unwrap() {
            for id in f.as_array().unwrap() {
                assert!((mesh.vertices_m()[id.as_u64().unwrap() as usize].x - 0.01).abs() < 1e-12);
            }
        }
        let mut bad = report.clone();
        bad["surface_interfaces"]["groups"][0]["triangle_ranges"][0] =
            json!([inside[0], inside[0] + 1]);
        assert!(prepare_report(&bad, &setup).is_err());
        let mut bad = report.clone();
        bad["surface_interfaces"]["unclassified_triangle_ranges"] =
            json!([[0, parsed.mesh().triangles().len() + 1]]);
        assert!(prepare_report(&bad, &setup).is_err());
        let mut bad = report.clone();
        bad.as_object_mut().unwrap().remove("surface_interfaces");
        assert!(prepare_report(&bad, &setup).is_err());
        let mut bad = setup.clone();
        bad["boundaries"][1]["selection"]["adjacent_label"] = json!(77);
        assert!(prepare_report(&report, &bad).is_err());
    }
}
